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
"""
This protocol runs ImmuneBuilder (ABodyBuilder2, NanoBodyBuilder2 and TCRBuilder2) to predict the 3D structure
of antibodies, nanobodies and T-cell receptors from their sequences.
"""

import os

from pwem.objects import AtomStruct
from pwem.protocols import EMProtocol
from pyworkflow.object import String
from pyworkflow.protocol import params

from immuno import Plugin as immunoPlugin
from ..constants import (IB_PROTEIN_TYPES, IB_PROGRAMS, IB_CHAINS, IB_NUMBERING_SCHEMES, IB_ANTIBODY, IB_NANOBODY,
                         IB_TCR)
from ..utils.immunebuilder_utils import (readFastaRecords, assignChains, checkSequences, writeChainFasta,
                                         renumberPdbConsecutively, readPdbChainSequences,
                                         compareInputAndModel, ImmuneBuilderInputError)

INPUT_FASTA = 'input.fasta'


class ProtImmuneBuilder(EMProtocol):
    """
    Predicts the structure of antibodies, nanobodies and T-cell receptors with ImmuneBuilder.

    AI Generated:

    ProtImmuneBuilder - User Manual

    Overview
    --------
    The ProtImmuneBuilder protocol runs ImmuneBuilder, a set of deep-learning models specialised in the
    structure of immune proteins: ABodyBuilder2 (antibodies), NanoBodyBuilder2 (nanobodies / VHH) and
    TCRBuilder2 (T-cell receptors). Given only the amino acid sequence of the variable domains, it produces an
    all-atom model whose side chains are refined with OpenMM, together with a per-residue error estimate.

    Inputs
    ------
    - **Protein type**: Antibody, Nanobody or TCR. It selects the predictor and the chains it needs:
        * Antibody: heavy (H) and light (L) chains.
        * Nanobody: a single heavy chain (H).
        * TCR: alpha (A) and beta (B) chains.
    - **Sequences file (FASTA)**: one record per chain. A record is assigned to a chain when its identifier is
      the chain letter (e.g. ">H", ">L") or contains heavy/light/alpha/beta. If the identifiers do not say
      which chain is which, the records are taken in the order listed above (H then L; A then B).
    - **Numbering scheme** (Antibody and Nanobody only): scheme used to number the residues of the output
      structure (imgt, chothia, kabat, aho, wolfguy, martin or raw). With imgt, chothia, kabat, aho, wolfguy
      and martin the numbering can skip positions and use insertion letters, which viewers such as PyMOL show
      as gaps in the sequence. With raw the residues are renumbered 1..N without gaps.
    - **Original weights** (TCR only): use the original TCRBuilder2 weights instead of TCRBuilder2+.
    - **Check for strained bonds**: verify the refined side chains and re-refine them if a strained bond is
      found. Disabling it is faster but may rarely leave unphysical side chains.

    Workflow
    --------
    1. The FASTA file is read, its chains are identified and validated (only the 20 standard residues are
       accepted) and a chain-labelled FASTA is written.
    2. The corresponding ImmuneBuilder predictor is run. It generates four models from an ensemble of deep
       learning networks, ranks them, and refines the best one.
    3. The top-ranked refined structure is registered as the output.

    Outputs
    -------
    - **outputAtomStruct**: the top-ranked, refined structure (PDB) with the error estimate stored as B-factor.
    - In the extra folder: the four unrefined models (rank0 to rank3) and the per-residue error estimates
      (error_estimates.npy). The summary reports the mean, minimum and maximum estimated error, and, per chain,
      the input and modelled lengths and the residues left out.
    - The viewer opens the model in PyMOL coloured by B-factor (blue = low error, red = high error).

    Interpretation
    --------------
    The error estimate is the predicted RMSD (in angstroms) of each residue, written in the B-factor column.
    Framework regions are usually predicted with sub-angstrom error, while the CDR loops, especially CDR H3
    (or CDR3 in TCRs), are the least reliable part of the model.

    Practical Recommendations
    -------------------------
    - ImmuneBuilder uses ANARCI to trim and number the sequences, so residues outside the variable domain
      (tags, protease sites, linkers, constant regions) are not modelled. The summary reports them.
    - Provide only the variable domain (Fv / VHH / V-alpha and V-beta); constant domains are not needed.
    - Sequences must be human or mouse in origin: ANARCI, used for the numbering, only accepts those species.
    - The prediction is fast and runs on CPU, so no GPU is required.

    Warnings
    --------
    - The model is a prediction: validate CDR conformations experimentally or with additional modelling
      before using them for docking or design.
    - Non-standard residues in the sequences are rejected.

    Final Perspective
    -----------------
    ProtImmuneBuilder gives a quick, sequence-only route to antibody, nanobody and TCR structures that can be
    used downstream for docking, epitope mapping or interaction analysis inside Scipion.
    """
    _label = 'immunebuilder'
    _references = ['Abanades2023']

    # -------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('proteinType', params.EnumParam, default=0, choices=IB_PROTEIN_TYPES,
                      label='Protein type: ',
                      help='Type of immune protein to model: Antibody (heavy and light chains), '
                           'Nanobody (single heavy chain) or TCR (alpha and beta chains).')

        form.addParam('inputFasta', params.FileParam, label='Sequences file (FASTA): ',
                      help='FASTA file with the sequences of the chains: H and L for an antibody, H for a '
                           'nanobody, A and B for a TCR. Records are matched to chains by their identifier '
                           '(H, L, A, B, heavy, light, alpha, beta); otherwise they are taken in that order.')

        group = form.addGroup('Parameters')
        group.addParam('numbering', params.EnumParam, default=0, choices=IB_NUMBERING_SCHEMES,
                       condition='proteinType != 2', label='Numbering scheme: ',
                       help='Scheme used to number the residues of the output structure.')
        group.addParam('originalWeights', params.BooleanParam, default=False, condition='proteinType == 2',
                       label='Use original TCRBuilder2 weights: ',
                       help='Use the original TCRBuilder2 weights instead of the improved TCRBuilder2+ ones.')
        group.addParam('strainCheck', params.BooleanParam, default=True,
                       label='Check for strained bonds: ', expertLevel=params.LEVEL_ADVANCED,
                       help='Check the refined side chains for strained bonds and re-refine them if found. '
                            'Disabling it is slightly faster but may rarely generate unphysical side chains.')

        form.addParallelSection(threads=4, mpi=1)

    # --------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareInputStep)
        self._insertFunctionStep(self.runImmuneBuilderStep)
        self._insertFunctionStep(self.createOutputStep)

    def prepareInputStep(self):
        chainSeqs = self._getChainSequences()
        writeChainFasta(chainSeqs, self._getExtraPath(INPUT_FASTA))

    def runImmuneBuilderStep(self):
        proteinType = self._getProteinType()
        outDir = os.path.abspath(self._getExtraPath('models'))
        immunoPlugin.runImmuneBuilder(self, IB_PROGRAMS[proteinType], self._getBuilderArgs(outDir))
        if proteinType != IB_TCR and self._getNumberingScheme() == 'raw':
            self._renumberModels(outDir)

    def _getNumberingScheme(self):
        return IB_NUMBERING_SCHEMES[self.numbering.get()]

    def _getBuilderArgs(self, outDir):
        fastaFile = os.path.abspath(self._getExtraPath(INPUT_FASTA))
        args = [f'-f {fastaFile}', f'-o {outDir}', '--to_directory', f'--n_threads {self.numberOfThreads.get()}']
        if self._getProteinType() != IB_TCR:
            args.append(f'-n {self._getNumberingScheme()}')
        elif self.originalWeights.get():
            args.append('--original_weights')
        if not self.strainCheck.get():
            args.append('--no_sidechain_bond_check')
        return ' '.join(args)

    @staticmethod
    def _renumberModels(outDir):
        for fileName in sorted(os.listdir(outDir)):
            if fileName.endswith('.pdb'):
                renumberPdbConsecutively(os.path.join(outDir, fileName))

    def createOutputStep(self):
        refinedFile = self.getModelFile()
        if not os.path.isfile(refinedFile):
            raise FileNotFoundError(f'ImmuneBuilder did not generate the refined model {refinedFile}.')

        atomStruct = AtomStruct(filename=refinedFile)
        atomStruct.origin = String()
        atomStruct.setAttributeValue('origin', 'ImmuneBuilder')

        self._defineOutputs(outputAtomStruct=atomStruct)

    # --------------------------- INFO functions -----------------------------------
    def _summary(self):
        summary = [f'Protein type: {self._getProteinType()}']
        if self.isFinished():
            stats = self._getErrorStats()
            if stats:
                summary.append('Estimated error (B-factor, A) of the top-ranked model:')
                summary.append(f'Mean: {stats["mean"]:.2f}   Min: {stats["min"]:.2f}   Max: {stats["max"]:.2f}')
                if 'npyMean' in stats:
                    summary.append(f'Mean error estimate (error_estimates.npy, sqrt of mean squared error): '
                                   f'{stats["npyMean"]:.2f}')
            summary += self._getTrimmingSummary()
        return summary

    def _methods(self):
        return [f'The structure of the {self._getProteinType().lower()} was predicted with ImmuneBuilder '
                f'({IB_PROGRAMS[self._getProteinType()]}) [Abanades2023].']

    def _validate(self):
        errors = immunoPlugin.validateImmuneBuilderInstallation()
        fastaFile = self.inputFasta.get()
        if fastaFile and os.path.isfile(fastaFile):
            try:
                errors += checkSequences(self._getChainSequences())
            except ImmuneBuilderInputError as e:
                errors.append(str(e))
        elif fastaFile:
            errors.append(f'FASTA file not found: {fastaFile}')
        return errors

    # --------------------------- UTILS functions -----------------------------------
    def _getProteinType(self):
        return IB_PROTEIN_TYPES[self.proteinType.get()]

    def getModelFile(self):
        return os.path.abspath(self._getExtraPath('models', 'final_model.pdb'))

    def _getErrorStats(self):
        modelFile = self.getModelFile()
        if not os.path.isfile(modelFile):
            return {}
        bfactors = []
        with open(modelFile) as f:
            for line in f:
                if line.startswith('ATOM') and line[12:16].strip() == 'CA':
                    bfactors.append(float(line[60:66]))
        if not bfactors:
            return {}
        stats = {'mean': sum(bfactors) / len(bfactors), 'min': min(bfactors), 'max': max(bfactors)}
        npyFile = self._getExtraPath('models', 'error_estimates.npy')
        if os.path.isfile(npyFile):
            import numpy as np
            stats['npyMean'] = float(np.sqrt(np.load(npyFile)).mean())
        return stats

    def _getTrimmingSummary(self):
        inputFile = self._getExtraPath(INPUT_FASTA)
        if not os.path.isfile(inputFile) or not os.path.isfile(self.getModelFile()):
            return []
        inputSeqs = dict(readFastaRecords(os.path.abspath(inputFile)))
        report = compareInputAndModel(inputSeqs, readPdbChainSequences(self.getModelFile()))

        lines = ['', 'ImmuneBuilder uses ANARCI for trimming and numbering the input sequences: only the residues '
                     'recognised as part of the variable domain are modelled.']
        lines += [self._getChainLine(chain, info) for chain, info in report.items()]
        if any(info['inputLength'] != info['modelLength'] for info in report.values()):
            lines.append('WARNING: the input sequence length differs from the length of the sequence in the '
                         'output structure.')
        return lines

    @staticmethod
    def _getChainLine(chain, info):
        line = f'Chain {chain}: input sequence {info["inputLength"]} aa, structure {info["modelLength"]} aa'
        if info['inputLength'] == info['modelLength']:
            return line
        if not info['contiguous']:
            return line + ' -> the modelled residues are not a contiguous part of the input'
        parts = [f'{len(info[key])} aa at the {label} ({info[key]})'
                 for key, label in (('nTerm', 'N-terminus'), ('cTerm', 'C-terminus')) if info[key]]
        return line + f' -> not modelled: {" and ".join(parts)}'

    def _getChainSequences(self):
        records = readFastaRecords(os.path.abspath(self.inputFasta.get()))
        return assignChains(records, self._getProteinType())
