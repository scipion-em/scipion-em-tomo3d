# **************************************************************************
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
"""Streaming contracts shared by the tomo3d protocols that process one input item per tsId.

Each protocol gets them by subclassing Tomo3dStreamingContract and saying how its input is built and what its
program leaves on disk. The generator runs on a real project with real Sets, with the step scheduling and the
poll sleep intercepted, so neither tomo3d nor an external dataset is needed.
"""
import json
import os
import unittest
from unittest import mock

import mrcfile
import numpy as np

import pyworkflow.protocol.constants as cons
from pyworkflow.protocol.protocol import FunctionStep
from tomo.tests.protocol_test_utils import SyntheticInputsTest, countReads, HiddenItems
from tomo3d.protocols import protocol_base
from tomo3d.protocols.protocol_base import outputTomo3dObjects


class Tomo3dStreamingContract(SyntheticInputsTest):
    """Subclasses set PROTOCOL, FAILED_OUTPUT, STEP_NAMES and PROGRAM_STEP, and implement the input hooks."""
    PROTOCOL = None
    PARAMS = {}
    OUTPUT = outputTomo3dObjects.tomograms.name
    FAILED_OUTPUT = None
    STEP_NAMES = ()
    PROGRAM_STEP = None  # The step that runs the tomo3d program, replaced by _programRan
    OUTPUT_STEP = 'createOutStep'
    CLOSE_STEP = 'closeOutputSetsStep'

    @classmethod
    def setUpClass(cls):
        if cls.PROTOCOL is None:
            raise unittest.SkipTest('Abstract streaming contract, run through the protocol subclasses')
        super().setUpClass()

    # --------------------------- hooks ---------------------------
    def _setInput(self, prot, tsIds, closed):
        """Point prot to a new published input with one item per tsId."""
        raise NotImplementedError

    def _appendInput(self, tsIds):
        """Add items to the input, as its producer would, and close it."""
        raise NotImplementedError

    def _getInput(self, prot):
        raise NotImplementedError

    def _programRan(self, prot, tsId):
        """Leave on disk what the program of the protocol writes for tsId: the output tomogram."""
        outFn = prot._getOutTomoFile(tsId)
        os.makedirs(os.path.dirname(outFn), exist_ok=True)
        with mrcfile.new(outFn, overwrite=True) as mrc:
            mrc.set_data(np.zeros((4, 16, 16), dtype=np.float32))

    # --------------------------- fixtures ---------------------------
    def _newProtocol(self, tsIds, closed=True):
        prot = self.proj.newProtocol(self.PROTOCOL, **self.PARAMS)
        self._setInput(prot, tsIds, closed)
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def _runTomo3dGenerator(self, prot, onPoll=None):
        """The tsIds the generator scheduled output steps for, and whether it closed the outputs."""
        scheduled, closed = self._runGenerator(prot, protocol_base, self.OUTPUT_STEP, self.CLOSE_STEP, onPoll=onPoll)
        return [arg if isinstance(arg, str) else arg.getTsId() for arg, *_ in scheduled], closed

    def _allSteps(self, prot):
        steps = []

        def insert(func, *args, **kwargs):
            steps.append((func, args))
            return len(steps)

        with mock.patch.object(prot, '_insertFunctionStep', side_effect=insert), \
                mock.patch.object(protocol_base.time, 'sleep'):
            prot.stepsGeneratorStep()
        return [(func, args) for func, args in steps if func.__name__ in self.STEP_NAMES]

    def _process(self, prot, tsId, programWrites=True):
        """Run the steps of tsId as scheduled, with the program replaced by _programRan. Returns the steps."""
        steps = [(func, args) for func, args in self._allSteps(prot)
                 if (args[0] if isinstance(args[0], str) else args[0].getTsId()) == tsId]
        for func, args in steps:
            if func.__name__ == self.PROGRAM_STEP:
                if programWrites:
                    self._programRan(prot, tsId)
                continue
            func(*args)
        prot.itemTsIdReadList = []
        return steps

    def _published(self, prot, name=None):
        output = getattr(prot, name or self.OUTPUT, None)
        return sorted(item.getTsId() for item in output) if output else []

    # ---------------------------- tests -----------------------------
    def testContinueProcessesAgainWhatFailedButNotWhatWasPublished(self):
        prot = self._newProtocol(['TS_01', 'TS_02', 'TS_03'])
        self._process(prot, 'TS_01')
        prot.failedItems = ['TS_02']
        self._process(prot, 'TS_02')
        self.assertEqual((self._published(prot), self._published(prot, self.FAILED_OUTPUT)), (['TS_01'], ['TS_02']))

        # What Continue rebuilds: the same run with every in-memory state lost
        prot.itemTsIdReadList, prot.failedItems = [], []
        prot.__dict__.pop('_failedOutputsDropped', None)  # a new execution
        scheduled, closed = self._runTomo3dGenerator(prot)

        self.assertEqual(sorted(scheduled), ['TS_02', 'TS_03'],
                         "A published item is not processed again; a failed one is.")
        self.assertIsNone(getattr(prot, self.FAILED_OUTPUT, None),
                          "The failed output of the earlier run is dropped: it is made again with what fails now.")
        self.assertTrue(closed)

    def testARepeatedOutputStepPublishesOnce(self):
        prot = self._newProtocol(['TS_01'])
        steps = self._process(prot, 'TS_01')
        tomoFn = prot._getOutTomoFile('TS_01')
        written = os.stat(tomoFn).st_mtime_ns

        func, args = [(f, a) for f, a in steps if f.__name__ == self.OUTPUT_STEP][0]
        func(*args)  # Run again (it was not marked as finished before a crash)

        self.assertEqual(self._published(prot), ['TS_01'])
        self.assertEqual(os.stat(tomoFn).st_mtime_ns, written, "The tomogram of a published item was rewritten.")

    def testAnItemWhoseResultIsMissingFailsAlone(self):
        prot = self._newProtocol(['TS_01', 'TS_02'])
        # The program left nothing for TS_01: it must go to the failed output, not vanish
        self._process(prot, 'TS_01', programWrites=False)
        self._process(prot, 'TS_02')

        self.assertEqual((self._published(prot), self._published(prot, self.FAILED_OUTPUT)), (['TS_02'], ['TS_01']))

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProtocol(['TS_01'])

        # Continue only has what each step stored, not the objects it was created with
        firstArgs = {func.__name__: json.loads(FunctionStep(func, func.__name__, *args).argsStr.get())[0]
                     for func, args in self._allSteps(prot)}

        self.assertEqual(firstArgs, {name: 'TS_01' for name in self.STEP_NAMES})

    def testAFailedRunStopsTheGeneratorWithoutClosingTheOutputs(self):
        prot = self._newProtocol(['TS_01'])
        prot.setStatus(cons.STATUS_FAILED)

        scheduled, closed = self._runTomo3dGenerator(prot)

        self.assertEqual(scheduled, [], "The executor is already joining the generator: it must not schedule more work.")
        self.assertFalse(closed)

    def testPollingOnlyReadsTheItemsItHasNotSeen(self):
        prot = self._newProtocol(['TS_01'], closed=False)
        patch, read = countReads(self._getInput(prot))

        def produce(polls):
            if polls == 4:  # TS_02 arrives after a few idle polls and the producer closes
                self._appendInput(['TS_02'])

        with patch:
            scheduled, closed = self._runTomo3dGenerator(prot, onPoll=produce)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'])
        self.assertTrue(closed)
        self.assertEqual(sorted(read), [1, 2], "Every poll re-read the whole input instead of only the items not seen yet.")

    def testAClosedInputIsWaitedForUntilAllItsItemsAreVisible(self):
        prot = self._newProtocol(['TS_01', 'TS_02'])
        # The producer closed declaring two items, but TS_02 becomes visible two polls later
        with HiddenItems(self._getInput(prot), [2]) as hidden:
            scheduled, closed = self._runTomo3dGenerator(prot, onPoll=lambda polls: polls == 2 and hidden.show())

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'], "The outputs were closed before TS_02 was visible.")
        self.assertTrue(closed)

    def testAClosedInputThatNeverShowsAllItsItemsFails(self):
        prot = self._newProtocol(['TS_01', 'TS_02'])

        with HiddenItems(self._getInput(prot), [2]):
            with self.assertRaisesRegex(RuntimeError, 'not coming', msg="TS_02 was silently left out."):
                self._runTomo3dGenerator(prot)
