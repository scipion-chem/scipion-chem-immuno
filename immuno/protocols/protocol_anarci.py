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
This protocol runs ANARCI (Antibody Numbering and Antigen Receptor ClassIfication) on protein sequences and
returns the framework and CDR regions of every antibody or T-cell receptor variable domain found.
"""

import csv
import os

from pwem.objects import Sequence
from pwem.protocols import EMProtocol
from pyworkflow.object import String, Float, Integer
from pyworkflow.protocol import params

from pwchem.objects import SequenceROI, SetOfSequenceROIs

from immuno import Plugin as immunoPlugin
import immuno.scripts
from ..constants import (ANARCI_SCHEME_NAMES, ANARCI_SCHEMES, ANARCI_IG_ONLY_SCHEMES, ANARCI_RESTRICT_NAMES,
                         ANARCI_RESTRICT, ANARCI_SPECIES, ANARCI_OUTPUTS, ANARCI_OUT_CDRS, ANARCI_OUT_DOMAIN,
                         ANARCI_CHAIN_NAMES, ANARCI_REGION_SCHEMES)
from ..utils.anarci_utils import (loadAnarciResults, getRegionsOfDomain, getWholeDomain, getNotNumbered,
                                  DOMAIN_REGION)

INPUT_FASTA = 'input.fasta'
NUMBERING_JSON = 'anarci_numbering.json'
IMGT_JSON = 'anarci_imgt.json'


class ProtAnarci(EMProtocol):
    """
    Numbers antibody and T-cell receptor variable domains with ANARCI and extracts their CDRs and frameworks.

    AI Generated:

    ProtAnarci - User Manual

    Overview
    --------
    The ProtAnarci protocol runs ANARCI (Antibody Numbering and Antigen Receptor ClassIfication, Dunbar and Deane
    2016). For every input sequence, ANARCI looks for antibody (heavy, kappa, lambda) and T-cell receptor (alpha,
    beta, gamma, delta) variable domains, classifies the chain and species, and numbers every residue with the
    chosen numbering scheme. The protocol then uses those numbers to split each domain into its framework
    regions (FR1-FR4) and complementarity-determining regions (CDR1-CDR3).

    The output is a SetOfSequenceROIs, which can be explored as a table with "Analyze Results". Each
    sequence ROI is a region of the input sequence (a CDR, a framework or the whole variable domain) with its
    position in the input sequence and the following attributes: region type, chain type, species,
    numbering scheme, first and last position in the numbering scheme, E-value and bit score of the HMM hit and,
    if requested, the closest V and J germlines.

    Inputs
    ------
    - Input sequences: a Sequence or a SetOfSequences (a FASTA file can be loaded with the import sequences
      protocols).
    - Numbering scheme: see the section below.
    - Restrict to: limit the receptor chains that ANARCI is allowed to recognise.
    - Assign germline: assign the closest V and J germline genes to every domain.
    - Species for germline assignment: when germlines are assigned, restrict the search to one species. If
      not set, only human and mouse germlines are considered.
    - Bit score threshold: minimum HMMER score to accept an alignment (default 80). Lowering it makes the
      recognition more permissive, useful for heavily engineered molecules, but too low values can produce
      false positives on other Ig-like proteins.
    - Regions to output: only the CDRs, CDRs and frameworks, or the whole numbered variable domain.
    - Save HMMER hit tables: write the domain hit tables of every sequence to the extra folder.

    Numbering schemes
    -----------------
    Currently implemented schemes: IMGT, Chothia (IGs only), Kabat (IGs only), Martin / Enhanced Chothia
    (IGs only), AHo and Wolfguy (IGs only).

    Currently recognisable species (chains): Human (heavy, kappa, lambda, alpha, beta), Mouse (heavy, kappa,
    lambda, alpha, beta), Rat (heavy, kappa, lambda), Rabbit (heavy, kappa, lambda), Pig (heavy, kappa,
    lambda) and Rhesus Monkey (heavy, kappa). Other species may still be numbered correctly and the chain type
    recognised but the species be incorrect, e.g. llama VHH.

    - IMGT: has 128 possible positions for all antigen receptor types. These are supposed to be structurally
      equivalent. In theory these are supposed to account for all possible positions. However, insertions are
      possible especially at CDR3. ANARCI gives the insertion codes as letters. Insertions at CDR3 are placed
      symmetrically about IMGT positions 111 and 112, e.g. 111-ABCD DCBA-112.
    - Kabat: is defined for heavy and light antibody chains only (in ANARCI). Positions in the two chain types
      are not equivalent. Insertions occur at specific positions and can occur in both the framework and the
      CDRs. They are annotated from A to Z, e.g. 100ABCDEFGH 101.
    - Chothia: is defined for heavy and light antibody chains only (in ANARCI). Numbering in the two chain
      types are not equivalent. Insertions occur at specific positions and can occur in both the framework and
      the CDRs. They are annotated from A to Z, e.g. 100ABCDEFGH 101. It differs to the Kabat scheme by the
      position it places the insertions at CDRH1.
    - Martin: is defined for heavy and light antibody chains only. Numbering in the two chain types are not
      equivalent. Insertions occur at specific positions and can occur in both the framework and the CDRs. They
      are annotated from A to Z, e.g. 100ABCDEFGH 101. It differs to the Chothia scheme by the position it
      places the certain insertions in the framework. It is also referred to as the enhanced Chothia scheme.
    - AHo: has 149 possible positions for all antigen receptor types. These are supposed to be structurally
      equivalent. The AHo scheme's large number of positions is supposed to account for all possible positions
      without the need for specifying insertion positions. In ANARCI, extra residues in the framework may be
      represented by insertions although these are unlikely to occur in natural sequences.
    - Wolfguy: is defined for heavy and light antibody chains. Numbering in the two chain types are not
      equivalent. Different regions of the domain are denoted by a range of numbers. Many possible positions in
      the CDRs mean that insertion codes are not required. In ANARCI, extra residues in the framework may be
      represented by insertions although these are unlikely to occur in natural sequences. The CDRs are
      numbered in an 'up' and 'down' direction. The annotations of CDRL1 is defined according to the canonical
      structure. In ANARCI this is recognised by taking a sequence similarity to hard coded sequence motifs for
      different lengths.

    CDR definitions
    ---------------
    The boundaries of the framework and CDR regions follow the chosen scheme for IMGT, Kabat, Chothia and Martin.
    ANARCI does not define regions for AHo and Wolfguy, so for these two schemes the regions are delimited with the
    IMGT definition (the residue labels reported in the table still use the chosen scheme). Chothia, Kabat,
    Martin and Wolfguy are defined only for immunoglobulins, so T-cell receptors are ignored with them.

    Outputs
    -------
    - outputROIs: SetOfSequenceROIs with the requested regions of every numbered domain.
    - extra/anarci_regions.csv: the same table in CSV format.
    - extra/anarci_numbering.json: the complete per-residue numbering of every domain.

    Practical Recommendations
    -------------------------
    - Only the variable domain is numbered. Residues before or after it (tags, linkers, constant regions,
      protease sites) are not part of any region; the summary reports how many were left out of every domain.
    - A sequence with several variable domains (for instance a scFv) yields one set of regions per domain.
    - The same ANARCI is used by ImmuneBuilder to trim and number its input sequences, so the domain boundaries
      reported here are the ones that ImmuneBuilder models.
    - This protocol runs inside the ImmuneBuilder conda environment, which also provides ANARCI and HMMER.
    """
    _label = 'anarci'
    _references = ['Dunbar2016']

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    def _defineParams(self, form):
        form.addSection(label='Input')
        form.addParam('inputSequences', params.PointerParam, pointerClass='Sequence, SetOfSequences',
                      label='Input sequences: ',
                      help='Sequence or set of sequences to be numbered. A FASTA file can be loaded with the '
                           'import sequences protocols.')

        form.addSection(label='ANARCI')
        form.addParam('scheme', params.EnumParam, choices=ANARCI_SCHEME_NAMES, default=0,
                      label='Numbering scheme: ',
                      help='Numbering scheme applied to the variable domains: IMGT (default), Chothia, Kabat, '
                           'Martin (Enhanced Chothia), AHo or Wolfguy.\n\nChothia, Kabat, Martin and Wolfguy are '
                           'defined only for immunoglobulins; T-cell receptors are ignored with them. For AHo and '
                           'Wolfguy the framework/CDR boundaries use the IMGT definition.')
        form.addParam('restrict', params.EnumParam, choices=ANARCI_RESTRICT_NAMES, default=0,
                      label='Restrict to: ', help='Restrict ANARCI to recognise only certain types of receptor '
                                                  'chains: ig, tr, heavy, light or a single chain type '
                                                  '(H, K, L, A, B).')
        form.addParam('assignGermline', params.BooleanParam, default=False, label='Assign germline: ',
                      help='Assign the V and J germlines to every domain. The most sequence-identical '
                           'germline is selected, which can identify the species more accurately than the best '
                           'HMM hit.')
        form.addParam('species', params.EnumParam, choices=ANARCI_SPECIES, default=0, condition='assignGermline',
                      label='Species for germline assignment: ',
                      help='Restrict the germline assignment to one species. If not specified, only human and '
                           'mouse germlines are considered.')
        form.addParam('bitScore', params.FloatParam, default=80, expertLevel=params.LEVEL_ADVANCED,
                      label='Bit score threshold: ',
                      help='Minimum HMMER bit score to accept an alignment. Lowering it helps with heavily '
                           'engineered molecules but too low values give false positives on other Ig-like '
                           'proteins.')
        form.addParam('outRegions', params.EnumParam, choices=ANARCI_OUTPUTS, default=0,
                      label='Regions to output: ',
                      help='CDRs only, CDRs and frameworks (FR1-FR4), or the whole numbered variable domain.')
        form.addParam('saveHits', params.BooleanParam, default=False, expertLevel=params.LEVEL_ADVANCED,
                      label='Save HMMER hit tables: ',
                      help='Write the domain hit tables of every sequence to extra/anarci_hits.txt.')
        form.addParallelSection(threads=4, mpi=1)

    def _insertAllSteps(self):
        self._insertFunctionStep(self.prepareInputStep)
        self._insertFunctionStep(self.runAnarciStep)
        self._insertFunctionStep(self.createOutputStep)

    def prepareInputStep(self):
        records = self._getInputRecords()
        with open(self._getExtraPath(INPUT_FASTA), 'w') as f:
            for i, (_, seq) in enumerate(records):
                f.write(f'>{i}\n{seq}\n')

    def runAnarciStep(self):
        scheme = self._getScheme()
        self._runAnarci(scheme, NUMBERING_JSON, hitTable=self.saveHits.get())
        if self._needsRegionScheme():
            self._runAnarci('imgt', IMGT_JSON)

    def createOutputStep(self):
        records = self._getInputRecords(withObjects=True)
        results = loadAnarciResults(self._getExtraPath(NUMBERING_JSON))
        regionResults = self._loadRegionResults(results)

        outROIs = SetOfSequenceROIs(filename=self._getPath('sequenceROIs.sqlite'))
        tableRows = []
        for i, (entry, (name, seq, seqObj)) in enumerate(zip(results, records)):
            nDomains = len(entry['domains'])
            for dIdx, domain in enumerate(entry['domains']):
                regionDomain = regionResults[i][dIdx] if regionResults else None
                for region in self._selectRegions(domain, regionDomain):
                    roiName = self._getRoiName(name, region['name'], dIdx, nDomains)
                    roi = self._buildROI(seqObj, roiName, region, domain)
                    outROIs.append(roi)
                    tableRows.append(self._getRow(name, dIdx, domain, region))

        self._writeTable(tableRows)
        if outROIs.getSize() > 0:
            self._defineOutputs(outputROIs=outROIs)
            self._defineSourceRelation(self.inputSequences.get(), outROIs)

    def _getScheme(self):
        return ANARCI_SCHEMES[ANARCI_SCHEME_NAMES[self.scheme.get()]]

    def _needsRegionScheme(self):
        return self._getScheme() not in ANARCI_REGION_SCHEMES

    def _getAllowedChains(self):
        allow = list(ANARCI_RESTRICT[ANARCI_RESTRICT_NAMES[self.restrict.get()]])
        if self._getScheme() in ANARCI_IG_ONLY_SCHEMES:
            allow = [c for c in allow if c in ('H', 'K', 'L')]
        return allow

    def _getSpecies(self):
        idx = self.species.get() if self.assignGermline.get() else 0
        return ['human', 'mouse'] if idx == 0 else [ANARCI_SPECIES[idx]]

    def _runAnarci(self, scheme, outName, hitTable=False):
        scriptPath = os.path.join(os.path.dirname(immuno.scripts.__file__), 'anarci_run.py')
        args = [scriptPath, '--fasta', os.path.abspath(self._getExtraPath(INPUT_FASTA)),
                '--out', os.path.abspath(self._getExtraPath(outName)), '--scheme', scheme,
                '--allow'] + self._getAllowedChains() + \
               ['--species'] + self._getSpecies() + \
               ['--bit_score_threshold', str(self.bitScore.get()), '--ncpu', str(self.numberOfThreads.get())]
        if self.assignGermline.get():
            args.append('--assign_germline')
        if hitTable:
            args += ['--hit_table', os.path.abspath(self._getExtraPath('anarci_hits.txt'))]
        immunoPlugin.runAnarci(self, ' '.join(args))

    def _loadRegionResults(self, results):
        if not self._needsRegionScheme():
            return None
        imgtResults = loadAnarciResults(self._getExtraPath(IMGT_JSON))
        matched = []
        for entry, imgtEntry in zip(results, imgtResults):
            doms = []
            for domain in entry['domains']:
                doms.append(next((d for d in imgtEntry['domains'] if d['seqStart'] == domain['seqStart'] and
                                  d['seqEnd'] == domain['seqEnd']), None))
            matched.append(doms)
        return matched

    def _selectRegions(self, domain, regionDomain):
        mode = ANARCI_OUTPUTS[self.outRegions.get()]
        if mode == ANARCI_OUT_DOMAIN:
            whole = getWholeDomain(domain)
            return [whole] if whole else []
        if self._needsRegionScheme() and regionDomain is None:
            return []
        regions = getRegionsOfDomain(domain, self._getScheme(), regionDomain)
        if mode == ANARCI_OUT_CDRS:
            regions = [r for r in regions if r['name'].startswith('CDR')]
        return regions

    def _getRoiName(self, seqName, region, dIdx, nDomains):
        domTag = f'_D{dIdx + 1}' if nDomains > 1 else ''
        return f'{seqName}{domTag}_{region}'

    def _buildROI(self, seqObj, roiName, region, domain):
        roiSeq = Sequence(sequence=region['sequence'], name=roiName, id=roiName, isAminoacids=True)
        roi = SequenceROI(sequence=seqObj, seqROI=roiSeq, roiIdx=region['start'], roiIdx2=region['end'])
        roi.setType(region['name'])
        roi._chainType = String(domain['chainType'])
        roi._chainName = String(ANARCI_CHAIN_NAMES.get(domain['chainType'], domain['chainType']))
        roi._species = String(domain['species'])
        roi._scheme = String(self._getScheme())
        roi._numFirst = String(region['first'])
        roi._numLast = String(region['last'])
        roi._evalue = Float(domain['evalue'])
        roi._bitScore = Float(domain['score'])
        if domain.get('vGene'):
            roi._vGene = String(domain['vGene'])
            roi._vIdentity = Float(domain['vIdentity'])
            roi._jGene = String(domain['jGene'])
            roi._jIdentity = Float(domain['jIdentity'])
        return roi

    def _getRow(self, seqName, dIdx, domain, region):
        return {'sequence': seqName, 'domain': dIdx + 1, 'region': region['name'], 'chain_type': domain['chainType'],
                'species': domain['species'], 'scheme': self._getScheme(), 'start': region['start'],
                'end': region['end'], 'first_position': region['first'], 'last_position': region['last'],
                'region_sequence': region['sequence'], 'evalue': domain['evalue'], 'bit_score': domain['score'],
                'v_gene': domain.get('vGene') or '', 'v_identity': domain.get('vIdentity') or '',
                'j_gene': domain.get('jGene') or '', 'j_identity': domain.get('jIdentity') or ''}

    def _writeTable(self, rows):
        cols = ['sequence', 'domain', 'region', 'chain_type', 'species', 'scheme', 'start', 'end', 'first_position',
                'last_position', 'region_sequence', 'evalue', 'bit_score', 'v_gene', 'v_identity', 'j_gene',
                'j_identity']
        with open(self._getExtraPath('anarci_regions.csv'), 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=cols)
            writer.writeheader()
            writer.writerows(rows)

    def _getInputRecords(self, withObjects=False):
        inp = self.inputSequences.get()
        seqs = [inp] if isinstance(inp, Sequence) else list(inp)
        records = []
        for i, s in enumerate(seqs):
            name = s.getId() or s.getSeqName() or f'seq{i + 1}'
            records.append((name, s.getSequence(), s))
        return records if withObjects else [(n, s) for n, s, _ in records]

    def _validate(self):
        errors = immunoPlugin.validateImmuneBuilderInstallation()
        return errors

    def _summary(self):
        summary = [f'Numbering scheme: {ANARCI_SCHEME_NAMES[self.scheme.get()]}']
        if self._getScheme() in ANARCI_IG_ONLY_SCHEMES:
            summary.append('This scheme is defined only for immunoglobulins: T-cell receptors are ignored.')
        elif self._needsRegionScheme():
            summary.append('Framework and CDR boundaries use the IMGT definition for this scheme.')
        if self.isFinished():
            summary += self._getResultsSummary()
        return summary

    def _getResultsSummary(self):
        numFile = self._getExtraPath(NUMBERING_JSON)
        if not os.path.exists(numFile):
            return []
        results = loadAnarciResults(numFile)
        lines = [f'Sequences analysed: {len(results)}']
        for entry in results:
            if not entry['domains']:
                lines.append(f'{entry["name"]}: no antibody or TCR variable domain found.')
            for dIdx, dom in enumerate(entry['domains']):
                lines += self._getDomainLines(entry, dIdx, dom)
        return lines

    @staticmethod
    def _getDomainLines(entry, dIdx, dom):
        chain = ANARCI_CHAIN_NAMES.get(dom['chainType'], dom['chainType'])
        line = (f'Sequence {entry["name"]} (domain {dIdx + 1}): {chain}, {dom["species"]}, '
                f'E-value {dom["evalue"]:.2g}, residues {dom["seqStart"] + 1}-{dom["seqEnd"] + 1} of '
                f'{len(entry["sequence"])}')
        if dom.get('vGene'):
            line += f', V: {dom["vGene"]}, J: {dom["jGene"]}'
        lines = [line]
        nTerm, cTerm = getNotNumbered(entry, dom)
        if nTerm or cTerm:
            shown = f' ({cTerm})' if cTerm and len(cTerm) <= 10 else ''
            lines.append(f'  Not numbered: {len(nTerm)} aa at the N-terminus, {len(cTerm)} aa at the '
                         f'C-terminus{shown}')
        return lines

    def _methods(self):
        return ['The antibody / TCR variable domains were numbered with ANARCI (Dunbar and Deane, 2016) using the '
                f'{ANARCI_SCHEME_NAMES[self.scheme.get()]} scheme.']
