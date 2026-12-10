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
from ..utils.immunebuilder_utils import (assignChains, renumberPdbConsecutively, readPdbChainSequences,
                                         compareInputAndModel, ImmuneBuilderInputError)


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

    def testRenumberPdbConsecutively(self):
        atoms = [('H', '   1', ' '), ('H', '   1', ' '), ('H', '  11', ' '), ('H', ' 111', 'A'), ('H', ' 112', ' ')]
        pdbFile = os.path.join(self.proj.getTmpPath(), 'renumber.pdb')
        with open(pdbFile, 'w') as f:
            for i, (chain, num, icode) in enumerate(atoms, 1):
                f.write(f'ATOM  {i:>5}  CA  ALA {chain}{num}{icode}   {1.0 * i:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.50           C\n')
            f.write('TER    1754      ALA H 112\n')
            f.write('CONECT    1    2\n')
        renumberPdbConsecutively(pdbFile)
        with open(pdbFile) as f:
            lines = f.read().splitlines()
        residues = [(line[22:26].strip(), line[26]) for line in lines if line.startswith('ATOM')]
        self.assertEqual(residues, [('1', ' '), ('1', ' '), ('2', ' '), ('3', ' '), ('4', ' ')])
        self.assertEqual(lines[-2], 'TER    1754      ALA H   4')
        self.assertEqual(lines[-1], 'CONECT    1    2')

    def testCompareInputAndModel(self):
        inputSeqs = {'H': 'QVQLVESSVTVSSALVPR', 'L': 'DIVMTQ'}
        modelSeqs = {'H': 'QVQLVESSVTVSS', 'L': 'DIVMTQ'}
        report = compareInputAndModel(inputSeqs, modelSeqs)
        self.assertEqual((report['H']['inputLength'], report['H']['modelLength']), (18, 13))
        self.assertEqual((report['H']['nTerm'], report['H']['cTerm']), ('', 'ALVPR'))
        self.assertEqual((report['L']['nTerm'], report['L']['cTerm']), ('', ''))

    def testReadPdbChainSequences(self):
        pdbFile = os.path.join(self.proj.getTmpPath(), 'chains.pdb')
        with open(pdbFile, 'w') as f:
            for i, (res, chain) in enumerate([('ALA', 'H'), ('ALA', 'H'), ('GLY', 'H'), ('SER', 'L')], 1):
                f.write(f'ATOM  {i:>5}  CA  {res} {chain}{i:>4}    {1.0 * i:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.50           C\n')
        self.assertEqual(readPdbChainSequences(pdbFile), {'H': 'AAG', 'L': 'S'})
