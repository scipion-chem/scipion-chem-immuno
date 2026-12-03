# -*- coding: utf-8 -*-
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
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os

from pyworkflow import Config
from pyworkflow.tests import setupTestProject, BaseTest

from ..protocols import ProtImmuneBuilder
from ..utils.immunebuilder_utils import assignChains, ImmuneBuilderInputError


class TestImmuneBuilder(BaseTest):
    SEQ_DIR = os.path.join(Config.SCIPION_TESTS, 'model_building_tutorial', 'Sequences')

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        setupTestProject(cls)
        cls.abFasta = os.path.join(cls.SEQ_DIR, 'antibody.fasta')
        cls.nbFasta = os.path.join(cls.SEQ_DIR, 'nanobody.fasta')

    def _runProt(self, proteinType, fasta):
        prot = self.newProtocol(ProtImmuneBuilder, proteinType=proteinType, inputFasta=fasta, numberOfThreads=4)
        self.launchProtocol(prot, wait=True)
        return prot

    def testChainAssignmentByName(self):
        recs = [('light_chain', 'DIVM'), ('heavy_chain', 'EVQL')]
        self.assertEqual(assignChains(recs, 'Antibody'), {'H': 'EVQL', 'L': 'DIVM'})

    def testChainAssignmentByOrder(self):
        recs = [('seq1', 'EVQL'), ('seq2', 'DIVM')]
        self.assertEqual(assignChains(recs, 'Antibody'), {'H': 'EVQL', 'L': 'DIVM'})

    def testWrongNumberOfChains(self):
        with self.assertRaises(ImmuneBuilderInputError):
            assignChains([('H', 'EVQL')], 'Antibody')

    def testAntibody(self):
        prot = self._runProt(0, self.abFasta)
        struct = getattr(prot, 'outputAtomStruct', None)
        self.assertIsNotNone(struct)
        self.assertTrue(os.path.isfile(struct.getFileName()))
        with open(struct.getFileName()) as f:
            chains = {l[21] for l in f if l.startswith('ATOM')}
        self.assertEqual(chains, {'H', 'L'})
        self.assertTrue(os.path.isfile(prot._getExtraPath('models', 'error_estimates.npy')))
        self.assertTrue(any('Mean' in line for line in prot._summary()))

    def testNanobody(self):
        prot = self._runProt(1, self.nbFasta)
        struct = getattr(prot, 'outputAtomStruct', None)
        self.assertIsNotNone(struct)
        with open(struct.getFileName()) as f:
            chains = {l[21] for l in f if l.startswith('ATOM')}
        self.assertEqual(chains, {'H'})
