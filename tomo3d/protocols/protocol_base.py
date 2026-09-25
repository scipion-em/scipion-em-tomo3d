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
import sqlite3
import typing
from enum import Enum
from os.path import join, exists
from typing import Union, List
import mrcfile
import numpy as np

from pwem import getExecStatusDir, appendStreamItem
from pwem.convert.headers import setMRCSamplingRate
from pyworkflow.object import Set, Boolean, Pointer
from pyworkflow.protocol import STEPS_PARALLEL, IntParam
from pyworkflow.utils import cyanStr, redStr, yellowStr
from pyworkflow.utils.retry_streaming import retry_on_sqlite_lock
from pwem.protocols import EMProtocol
from tomo.objects import Tomogram, SetOfTomograms, SetOfTiltSeries, TiltSeries
from tomo.protocols.protocol_base_streaming_tomo import ProtocolBaseStreamingTomo
from tomo.utils import writeTomoSidecar

logger = logging.getLogger(__name__)

# Inputs
IN_TS_SET = 'inputSetOfTiltSeries'
IN_TOMO_SET = 'inputSetTomograms'

# Failed outputs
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


class ProtBaseTomo3d(EMProtocol, ProtocolBaseStreamingTomo):
    """ Reconstruct tomograms from aligned tilt series using TOMO3D from
    Software from: https://sites.google.com/site/3demimageprocessing/
    Returns the set of tomograms
    """
    _possibleOutputs = outputTomo3dObjects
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
    def _insertAllSteps(self) -> None:
        inTsSet = self.getInputTsSet()
        if inTsSet.isStreamOpen():
            self._insertFunctionStep(self.stepsGeneratorStep,
                                     prerequisites=[],
                                     needsGPU=False)
        else:
            self._insertNonStreamingSteps()

    def _insertNonStreamingSteps(self):
        raise NotImplementedError('_insertNonStreamingSteps must be implemented by the child classes.')

    # ----- Hooks for the centralized streaming generator
    def _getStreamingInputSets(self):
        raise NotImplementedError('_getStreamingInputSets must be implemented by the child classes.')

    def _getStreamingOutputNames(self) -> str:
        return self._possibleOutputs.tomograms.name

    # ----- END OF Hooks for the centralized streaming generator

    def createOutputStep(self,
                         inPointer: Pointer,
                         inObj: Union[TiltSeries, Tomogram]):
        tsId = inObj.getTsId()
        logger.info(cyanStr(f'tsId = {tsId} - creating the output...'))
        outTomoFile = self._getOutTomoFile(tsId)
        setMRCSamplingRate(outTomoFile, inObj.getSamplingRate())

        outTomo = Tomogram(tsId=tsId)
        outTomo.copyInfo(inObj)
        outTomo.setFileName(outTomoFile)
        # Set the (dims-based, centered) default origin, matching the previously
        # working behaviour. copyInfo only carries over the input's origin (e.g. a
        # tilt-series identity), so without this the tomogram would register with a
        # wrong/zero origin.
        outTomo.setOrigin()
        if getattr(self, DO_EVEN_ODD, Boolean(False)).get():
            outTomo.setHalfMaps([self._getOutTomoFile(tsId, suffix=EVEN),
                                 self._getOutTomoFile(tsId, suffix=ODD)])

        try:

            self._registerOutput(outTomo, inPointer)

            # Streaming sidecar files
            execStatusDir = getExecStatusDir(self)
            if exists(execStatusDir):
                writeTomoSidecar(execStatusDir, outTomo)
                appendStreamItem(self, tsId)
        except Exception as e:
            logger.error(redStr(f'tsId = {tsId} -> Unable to register the output with '
                                f'exception {e}. Skipping... '))

    @retry_on_sqlite_lock(log=logger)
    def _registerOutput(self, outTomo: Tomogram, inPointer: Pointer) -> None:
        with self._lock:
            # Set of tomograms
            outTomoSet = self.getOutputSetOfTomograms(inPointer)
            try:
                # Data persistence
                outTomoSet.append(outTomo)
                outTomoSet.update(outTomo)
                outTomoSet.write()
                self._store(outTomoSet)
            except sqlite3.OperationalError as e:
                self._releaseOutputWriteLock(outTomoSet, outTomo.getTsId())
                raise e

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
            # Use the Set.create factory (NOT the raw constructor): the constructor's
            # first positional arg is not `filename`, so passing self._getPath() there
            # leaves _mapperPath EMPTY, and the first append() -> _getMapper() -> load()
            # then raises "Set.load: mapper path and prefix not set." .create() builds
            # <runDir>/tomograms.sqlite and sets the mapper path correctly.
            outputSet = SetOfTomograms.create(self._getPath(), template='tomograms')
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
            failedTsSet = getattr(self, OUTPUT_TS_FAILED_NAME, None)

            if failedTsSet:
                failedTsSet.enableAppend()
            else:
                logger.info(cyanStr('Create the set of failed TS'))
                failedTsSet = SetOfTiltSeries.create(self._getPath(), template='tiltseries', suffix='Failed')
                failedTsSet.copyInfo(inputSet)
                # setStreamState is an in-place setter that returns None; do NOT rebind
                # failedTsSet to its result (that made the output None and crashed the
                # failed-item registration path).
                failedTsSet.setStreamState(Set.STREAM_OPEN)
                self._defineOutputs(**{OUTPUT_TS_FAILED_NAME: failedTsSet})
                self._defineSourceRelation(inputPtr, failedTsSet)

            return failedTsSet

        else:
            failedTomos = getattr(self, OUTPUT_TOMOS_FAILED_NAME, None)
            if failedTomos:
                failedTomos.enableAppend()
            else:
                logger.info(cyanStr('Create the set of failed tomograms'))
                failedTomos = SetOfTomograms.create(self._getPath(), template='tomograms', suffix='Failed')
                failedTomos.copyInfo(inputSet)
                failedTomos.setStreamState(Set.STREAM_OPEN)
                self._defineOutputs(**{OUTPUT_TOMOS_FAILED_NAME: failedTomos})
                self._defineSourceRelation(inputPtr, failedTomos)

            return failedTomos

    @retry_on_sqlite_lock(log=logger)
    def addToOutFailedSet(self,
                          item: Union[TiltSeries, Tomogram]) -> None:
        """ Copy a failed input item into the failed output set."""
        tsId = item.getTsId()
        inputsAreTs = isinstance(item, TiltSeries)
        logger.info(cyanStr(f'Failed item ---> {tsId}'))
        try:
            with self._lock:
                inputSet = self.getInputTsSet(pointer=True) if inputsAreTs else self.getInputTomoSet(pointer=True)
                output = self.getOutputFailedSet(inputSet, inputsAreTs=inputsAreTs)
                # Idempotency guard against the set's own committed rows.
                if tsId in set(output.getUniqueValues(item.TS_ID_FIELD)):
                    logger.info(cyanStr(f'tsId = {tsId} -> already in the failed set; skipping.'))
                    return
                try:
                    newItem = item.clone()
                    output.append(newItem)
                    if inputsAreTs:
                        newItem.copyItems(item)
                        newItem.write()
                    output.update(newItem)
                    output.write()
                    self._store(output)
                except sqlite3.OperationalError as e:
                    # Roll back the partial append so the retry is a clean redo.
                    # rollbackFailedAppend lives on the set (_AppendRollbackMixin), so
                    # it works whether or not this protocol also inherits
                    # ProtocolBaseStreamingTomo.
                    try:
                        output.rollbackFailedAppend(tsId)
                    except Exception as rbErr:
                        logger.error(yellowStr(f'tsId = {tsId} -> rollback of failed append failed: {rbErr}'))
                    raise e
        except sqlite3.OperationalError:
            # Lock/busy: let the @retry_on_sqlite_lock decorator retry the whole op.
            raise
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
                        suffix: str = '') -> str:
        return join(self._getTsExtraDir(tsId), f'{tsId}{self._manageSuffix(suffix)}.mrc')

    def _getTmpTomoOutFName(self,
                            tsId: str,
                            suffix: str = '') -> str:
        return join(self._getTsTmpDir(tsId), f'{tsId}{self._manageSuffix(suffix)}.mrc')

    @staticmethod
    def _manageSuffix(suffix: str) -> str:
        return f'_{suffix}' if suffix else ''

    def _getTsTmpDir(self, tsId: str) -> str:
        return self._getTmpPath(tsId)

    def _getTsExtraDir(self, tsId: str) -> str:
        return self._getExtraPath(tsId)
