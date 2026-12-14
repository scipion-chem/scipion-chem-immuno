# **************************************************************************
# *
# * Authors:     Judith Maestro Ciria
# *
# * Natl. Center of Biotechnology CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os

from pyworkflow import Config
from pyworkflow.tests import setupTestProject, BaseTest

from pwchem.protocols import ProtChemImportSetOfSequences

from ..protocols import ProtAnarci
from ..utils.anarci_utils import getRegionsOfDomain, getWholeDomain


def fakeDomain(chainType, sequence, positions):
    residues = [{'pos': p, 'ins': '', 'aa': aa, 'idx': i} for i, (p, aa) in enumerate(zip(positions, sequence))]
    return {'chainType': chainType, 'residues': residues, 'seqStart': 0, 'seqEnd': len(sequence) - 1}


class TestAnarci(BaseTest):
    SEQ_DIR = os.path.join(Config.SCIPION_TESTS, 'model_building_tutorial', 'Sequences')

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        setupTestProject(cls)
        cls.abSeqs = cls._importFasta('antibody.fasta')
        cls.nbSeqs = cls._importFasta('nanobody.fasta')

    @classmethod
    def _importFasta(cls, fileName):
        prot = cls.newProtocol(ProtChemImportSetOfSequences, multiple=False,
                               filePath=os.path.join(cls.SEQ_DIR, fileName))
        cls.launchProtocol(prot)
        return prot.outputSequences

    def _runProt(self, seqs, **kwargs):
        prot = self.newProtocol(ProtAnarci, numberOfThreads=2, **kwargs)
        prot.inputSequences.set(seqs)
        self.launchProtocol(prot, wait=True)
        return prot

    def testRegionsImgt(self):
        dom = fakeDomain('H', 'ABCDEFGH', [1, 26, 27, 38, 39, 56, 105, 128])
        regions = {r['name']: r for r in getRegionsOfDomain(dom, 'imgt')}
        self.assertEqual(regions['FR1']['sequence'], 'AB')
        self.assertEqual(regions['CDR1']['sequence'], 'CD')
        self.assertEqual(regions['CDR3']['sequence'], 'G')
        self.assertEqual((regions['CDR1']['start'], regions['CDR1']['end']), (3, 4))

    def testRegionsKabatHeavyAndLight(self):
        heavy = fakeDomain('H', 'ABC', [30, 31, 35])
        light = fakeDomain('K', 'ABC', [23, 24, 34])
        self.assertEqual({r['name']: r['sequence'] for r in getRegionsOfDomain(heavy, 'kabat')},
                         {'FR1': 'A', 'CDR1': 'BC'})
        self.assertEqual({r['name']: r['sequence'] for r in getRegionsOfDomain(light, 'kabat')},
                         {'FR1': 'A', 'CDR1': 'BC'})

    def testWholeDomain(self):
        whole = getWholeDomain(fakeDomain('H', 'ABC', [1, 2, 3]))
        self.assertEqual((whole['sequence'], whole['start'], whole['end']), ('ABC', 1, 3))

    def testAntibodyCDRs(self):
        prot = self._runProt(self.abSeqs, assignGermline=True)
        rois = getattr(prot, 'outputROIs', None)
        self.assertIsNotNone(rois, 'No ROIs were generated')
        self.assertEqual(rois.getSize(), 6)
        types = sorted(r.getType() for r in rois)
        self.assertEqual(types, ['CDR1', 'CDR1', 'CDR2', 'CDR2', 'CDR3', 'CDR3'])
        for roi in rois:
            i, j = roi.getROIIdxs()
            self.assertEqual(roi.getSequence()[i - 1:j], roi.getROISequence())
        self.assertTrue(os.path.exists(prot._getExtraPath('anarci_regions.csv')))
        self.assertIn('Numbering scheme: IMGT', '\n'.join(prot._summary()))

    def testNanobodyAllRegionsKabat(self):
        prot = self._runProt(self.nbSeqs, scheme=2, outRegions=1)
        rois = getattr(prot, 'outputROIs', None)
        self.assertIsNotNone(rois)
        self.assertEqual(sorted({r.getType() for r in rois}),
                         ['CDR1', 'CDR2', 'CDR3', 'FR1', 'FR2', 'FR3', 'FR4'])

    def testAhoUsesImgtRegions(self):
        prot = self._runProt(self.nbSeqs, scheme=4)
        rois = getattr(prot, 'outputROIs', None)
        self.assertIsNotNone(rois)
        self.assertEqual(rois.getSize(), 3)
