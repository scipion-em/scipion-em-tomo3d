# **************************************************************************
# *
# * Authors:     Scipion Team
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import logging
import time
import typing
from enum import Enum
from os.path import join
from typing import Union, List

import mrcfile
import numpy as np

from pwem.convert.headers import setMRCSamplingRate
from pyworkflow.object import Set, Boolean, Pointer
from pyworkflow.protocol import STEPS_PARALLEL, IntParam
from pyworkflow.utils import cyanStr, redStr
from pyworkflow.utils.retry_streaming import retry_on_sqlite_lock
from tomo.protocols import ProtTomoBase
from tomo.protocols.protocol_streaming_base import TomoStreamingBase, TsInputCursor
from pwem.protocols import EMProtocol
from tomo.objects import Tomogram, SetOfTomograms, SetOfTiltSeries, TiltSeries

logger = logging.getLogger(__name__)

# Inputs
IN_TS_SET = 'inputSetOfTiltSeries'
IN_TOMO_SET = 'inputSetTomograms'

# Outputs
OUTPUT_TS_FAILED_NAME = "FailedTiltSeries"
OUTPUT_TOMOS_FAILED_NAME = "FailedTomograms"

# Odd/even
EVEN = 'even'
ODD = 'odd'
DO_EVEN_ODD = 'doEvenOdd'

# Extensions
ST_EXT = '.st'
MRC_EXT = '.mrc'
MRCS_EXT = '.mrcs'
RAWTLT_EXT = '.rawtlt'


class outputTomo3dObjects(Enum):
    tomograms = SetOfTomograms


class ProtBaseTomo3d(EMProtocol, ProtTomoBase, TomoStreamingBase):
    """ Reconstruct tomograms from aligned tilt series using TOMO3D from
    Software from: https://sites.google.com/site/3demimageprocessing/
    Returns the set of tomograms
    """
    _OUTNAME = outputTomo3dObjects.tomograms.name
    _possibleOutputs = {_OUTNAME: SetOfTomograms}
    stepsExecutionMode = STEPS_PARALLEL

    # --------------------------- DEFINE param functions --------------------------------------------
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.itemTsIdReadList = []
        self.failedItems = []

    @classmethod
    def worksInStreaming(cls):
        return True

    @staticmethod
    def _insertBinThreadsParam(form):
        form.addParam('binThreads', IntParam,
                      label='threads',
                      default=4,
                      help='Number of threads used by tomo3d each time it is called in the protocol execution. For '
                           'example, if 2 Scipion threads and 3 tomo3d threads are set, the tomograms will be '
                           'processed in groups of 2 at the same time with a call of tomo3d with 3 threads each, so '
                           '6 threads will be used at the same time. Beware the memory of your machine has '
                           'memory enough to load together the number of tomograms specified by Scipion threads.')

    # --------------------------- INSERT steps functions --------------------------------------------
    def _runStreaming(self, inSet: Set, scheduleItem: typing.Callable[[str], int]) -> None:
        """ Schedule the steps of every input item as it arrives, with scheduleItem(tsId) returning the id of
        its last step, and close the outputs once the input is complete. """
        closeSetStepDeps = []
        self.readingOutput()

        cursor = TsInputCursor()
        while True:
            if self._streamingMustStop():
                logger.info(redStr('The run is over, no more items will be processed.'))
                break
            # Read before discovering: once the producer is closed, this poll sees everything it holds
            inputClosed = not inSet.isStreamOpen()
            with self._lock:
                self._refreshEmptyPendingTs(inSet, cursor)
                # Closed and complete: everything the producer declares has been seen
                inputComplete = self._discoverTs(inSet, cursor, set(self.itemTsIdReadList), inputClosed)

            # A tilt series is pending until it has tilt images
            for tsId in sorted(tsId for tsId, (_, size) in cursor.pending.items() if size > 0):
                del cursor.pending[tsId]
                closeSetStepDeps.append(scheduleItem(tsId))
                logger.info(cyanStr(f"Steps created for tsId = {tsId}"))
                self.itemTsIdReadList.append(tsId)

            if inputComplete:
                # What is left has nothing to process
                if cursor.pending:
                    logger.info(cyanStr(f'Items without images: {sorted(cursor.pending)}'))
                logger.info(cyanStr('Input set closed.\n'))
                self._insertFunctionStep(self.closeOutputSetsStep,
                                         self._OUTNAME,
                                         prerequisites=closeSetStepDeps,
                                         needsGPU=False)
                break

            time.sleep(10)
            if inSet.isStreamOpen():
                with self._lock:
                    inSet.loadAllProperties()  # refresh status for the streaming

    def createOutStep(self, tsId: str):
        if tsId in self._getPublishedTsIds():
            # Published by a previous execution of this step, e.g. before a Continue: nothing is written again
            logger.info(cyanStr(f'tsId = {tsId} -> already in the outputs, skipping.'))
            return
        inObj = self._getInputItem(tsId)
        if tsId not in self.failedItems:
            try:
                outTomoFile = self._getOutTomoFile(tsId)
                setMRCSamplingRate(outTomoFile, inObj.getSamplingRate())
                self._registerOutput(self._getInputPointer(), inObj, outTomoFile)
                return
            except Exception as e:
                # One item failing must not take the whole run down, nor vanish from the outputs
                logger.error(redStr(f'tsId = {tsId} -> Unable to register the output with exception {e}.'))
        self.addToOutFailedSet(inObj)

    def createOutputStep(self,
                         inPointer: Pointer,
                         inObj: Union[TiltSeries, Tomogram]):
        tsId = inObj.getTsId()
        outTomoFile = self._getOutTomoFile(tsId)
        setMRCSamplingRate(outTomoFile, inObj.getSamplingRate())
        try:
            self._registerOutput(inPointer, inObj, outTomoFile)
        except Exception as e:
            logger.error(redStr(f'tsId = {tsId} -> Unable to register the output with '
                                f'exception {e}. Skipping... '))

    @retry_on_sqlite_lock(log=logger)
    def _registerOutput(self,
                        inPointer: Pointer,
                        inObj: Union[TiltSeries, Tomogram],
                        outTomoFile: str):
        tsId = inObj.getTsId()
        with self._lock:
            # Set of tomograms
            outputTomos = self.getOutputSetOfTomograms(inPointer)
            # Tomograms
            tomo = Tomogram(tsId=tsId)
            tomo.copyInfo(inObj)
            tomo.setFileName(outTomoFile)
            tomo.setOrigin()
            if getattr(self, DO_EVEN_ODD, Boolean(False)).get():
                tomo.setHalfMaps([self._getOutTomoFile(tsId, suffix=EVEN),
                                  self._getOutTomoFile(tsId, suffix=ODD)])
            outputTomos.append(tomo)
            outputTomos.update(tomo)
            # Data persistence
            outputTomos.write()
            self._store(outputTomos)
            # Close explicitly the outputs (for streaming)
            for outputName in self._possibleOutputs.keys():
                output = getattr(self, outputName, None)
                if output:
                    output.close()

    def closeOutputSetsStep(self, attrib: Union[List[str], str]):
        self._closeOutputSet()
        attribList = [attrib] if type(attrib) is str else attrib
        failedOutputList = []
        for attr in attribList:
            outTsSet = getattr(self, attr, None)
            if not outTsSet or (outTsSet and len(outTsSet) == 0):
                failedOutputList.append(attr)
        if failedOutputList:
            raise Exception(f'No output/s {failedOutputList} were generated. Please check the '
                            f'Output Log > run.stdout and run.stderr')

    # --------------------------- OUTPUTS functions --------------------------------------------
    def getOutputSetOfTomograms(self,
                                inputPtr: Pointer) -> SetOfTomograms:
        inputSet = inputPtr.get()
        attribName = outputTomo3dObjects.tomograms.name
        outputSet = getattr(self, attribName, None)

        if outputSet:
            outputSet.enableAppend()
        else:
            outputSet = self._createSetOfTomograms()
            outputSet.copyInfo(inputSet)
            outputSet.setStreamState(Set.STREAM_OPEN)

            self._defineOutputs(**{attribName: outputSet})
            self._defineSourceRelation(inputPtr, outputSet)

        return outputSet

    def getOutputFailedSet(self,
                           inputPtr: Pointer,
                           inputsAreTs: bool = True) -> Union[SetOfTiltSeries, SetOfTomograms]:
        """ Create output set for failed TS or tomograms. """
        inputSet = inputPtr.get()
        if inputsAreTs:
            failedTs = getattr(self, OUTPUT_TS_FAILED_NAME, None)

            if failedTs:
                failedTs.enableAppend()
            else:
                logger.info(cyanStr('Create the set of failed TS'))
                failedTs = self._createSetOfTiltSeries(suffix='Failed')
                failedTs.copyInfo(inputSet)
                failedTs.setStreamState(Set.STREAM_OPEN)
                self._defineOutputs(**{OUTPUT_TS_FAILED_NAME: failedTs})
                self._defineSourceRelation(inputPtr, failedTs)

            return failedTs

        else:
            failedTomos = getattr(self, OUTPUT_TOMOS_FAILED_NAME, None)
            if failedTomos:
                failedTomos.enableAppend()
            else:
                logger.info(cyanStr('Create the set of failed tomograms'))
                failedTomos = self._createSetOfTomograms(suffix='Failed')
                failedTomos.copyInfo(inputSet)
                failedTomos.setStreamState(Set.STREAM_OPEN)
                self._defineOutputs(**{OUTPUT_TOMOS_FAILED_NAME: failedTomos})
                self._defineSourceRelation(inputPtr, failedTomos)

            return failedTomos

    @retry_on_sqlite_lock(log=logger)
    def addToOutFailedSet(self,
                          item: Union[TiltSeries, Tomogram]) -> None:
        """ Just copy input item to the failed output set. """
        tsId = item.getTsId()
        logger.info(cyanStr(f'Failed TS ---> {tsId}'))
        try:
            inputsAreTs = True if isinstance(item, TiltSeries) else False
            with self._lock:
                failedName = OUTPUT_TS_FAILED_NAME if inputsAreTs else OUTPUT_TOMOS_FAILED_NAME
                failed = getattr(self, failedName, None)
                if failed and tsId in failed.getTSIds():
                    return  # Already registered by a previous execution of the step
                inputSet = self.getInputTsSet(pointer=True) if inputsAreTs else self.getInputTomoSet(pointer=True)
                output = self.getOutputFailedSet(inputSet, inputsAreTs=inputsAreTs)
                newItem = item.clone()
                newItem.copyInfo(item)
                output.append(newItem)

                if inputsAreTs:
                    newItem.copyItems(item)
                    newItem.write()

                output.update(newItem)
                output.write()
                self._store(output)
                # Close explicitly the outputs (for streaming)
                output.close()
        except Exception as e:
            logger.error(redStr(f'tsId = {tsId} -> Unable to register the failed output with '
                                f'exception {e}. Skipping... '))

    # --------------------------- INFO functions --------------------------------------------

    # --------------------------- UTILS functions --------------------------------------------
    def getInputTsSet(self, pointer: bool = False) -> typing.Union[Pointer, SetOfTiltSeries]:
        tsSetPointer = getattr(self, IN_TS_SET)
        return tsSetPointer if pointer else tsSetPointer.get()

    def getInputTomoSet(self, pointer: bool = False) -> Union[Pointer, SetOfTomograms]:
        tomoSetPointer = getattr(self, IN_TOMO_SET)
        return tomoSetPointer if pointer else tomoSetPointer.get()

    def readingOutput(self) -> None:
        """ What is already in the outputs is done: Continue does not process it again.

        What failed before is not done: Continue processes it again. The failed outputs are dropped here and
        made again with whatever fails this time, so they never list an item processed well since. """
        # Once per execution: what fails in this one stays listed
        for outputName in (OUTPUT_TS_FAILED_NAME, OUTPUT_TOMOS_FAILED_NAME):
            failedSet = getattr(self, outputName, None)
            if failedSet is not None and not getattr(self, '_failedOutputsDropped', False):
                self.info(cyanStr(f'{outputName}: processing again what failed before'))
                self.deleteOutput(failedSet)
        self._failedOutputsDropped = True
        self.itemTsIdReadList.extend(sorted(self._getPublishedTsIds()))
        if self.itemTsIdReadList:
            self.info(cyanStr(f'TsIds processed: {self.itemTsIdReadList}'))
        else:
            self.info(cyanStr('No elements have been processed yet'))

    def _getPublishedTsIds(self) -> set:
        tsIds = set()
        for outputName in (self._OUTNAME, OUTPUT_TS_FAILED_NAME, OUTPUT_TOMOS_FAILED_NAME):
            output = getattr(self, outputName, None)
            if output:
                tsIds.update(output.getTSIds())
        return tsIds

    def _getInputPointer(self) -> Pointer:
        """ The pointer to the Set whose items the protocol processes. """
        raise NotImplementedError

    def _getInputItem(self, tsId: str) -> Union[TiltSeries, Tomogram]:
        """ The input item of tsId: steps receive tsIds, which Continue can store and give back. """
        with self._lock:
            return self._getInputPointer().get().getItem('_tsId', tsId).clone()

    def rotXTomo(self,
                 tsId: str,
                 suffix: str = '') -> None:
        """Result of the reconstruction must be rotated 90 degrees around the X
        axis to recover the original orientation (due to tomo3d design)"""
        logger.info(cyanStr(f'tsId = {tsId}: rotating the tomogram {suffix.upper()}...'))
        inTomoFile = self._getTmpTomoOutFName(tsId, suffix=suffix)
        outTomoFile = self._getOutTomoFile(tsId, suffix=suffix)

        with mrcfile.mmap(inTomoFile, mode='r', permissive=True) as mrc:
            rotData = np.rot90(mrc.data)

        with mrcfile.mmap(outTomoFile, mode='w+') as mrc:
            mrc.set_data(rotData)

    def getTmpFile(self,
                   tsId: str,
                   ext: str = ST_EXT,
                   suf: str = '') -> str:
        baseName = tsId if not suf else f'{tsId}_{suf}'
        ext = ext if ext.startswith('.') else f'.{ext}'
        return self._getTmpPath(f'{baseName}{ext}')

    def getEvenTsTmpFile(self,
                         tsId: str,
                         ext: str = ST_EXT) -> str:
        return self.getTmpFile(tsId, ext, suf=EVEN)

    def getOddTsTmpFile(self,
                        tsId: str,
                        ext: str = ST_EXT) -> str:
        return self.getTmpFile(tsId, ext, suf=ODD)

    def getTsTmpFile(self,
                     tsId: str,
                     ext: str = ST_EXT) -> str:
        return self.getTmpFile(tsId, ext)

    def getWorkingDirName(self, tsId: str) -> str:
        return self._getTmpPath(tsId)

    def _getOutTomoFile(self,
                        tsId: str,
                        suffix: str='') -> str:
        return join(self._getTsExtraDir(tsId), f'{tsId}{self._manageSuffix(suffix)}.mrc')

    def _getTmpTomoOutFName(self,
                            tsId: str,
                            suffix: str='') -> str:
        return join(self._getTsTmpDir(tsId), f'{tsId}{self._manageSuffix(suffix)}.mrc')

    @staticmethod
    def _manageSuffix(suffix: str) -> str:
        return f'_{suffix}' if suffix else ''

    def _getTsTmpDir(self, tsId: str) -> str:
        return self._getTmpPath(tsId)

    def _getTsExtraDir(self, tsId: str) -> str:
        return self._getExtraPath(tsId)

