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
"""Helpers to turn a user FASTA file into the chain-labelled FASTA that ImmuneBuilder expects."""

from ..constants import IB_CHAINS, IB_CHAIN_ALIASES

VALID_RESIDUES = set('ACDEFGHIKLMNPQRSTVWY')


class ImmuneBuilderInputError(Exception):
    pass


def readFastaRecords(fastaFile):
    """Return a list of (header, sequence) with the header's first word and the sequence in upper case."""
    records, header, buf = [], None, []
    with open(fastaFile) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(buf).upper()))
                words = line[1:].split()
                header, buf = (words[0] if words else ''), []
            elif header is not None:
                buf.append(line)
    if header is not None:
        records.append((header, ''.join(buf).upper()))
    return records


def _matchesChain(header, chain):
    head = header.upper()
    if head == chain or head.split('_')[-1] == chain or head.split(':')[-1] == chain:
        return True
    return any(alias in head for alias in IB_CHAIN_ALIASES[chain])


def assignChains(records, proteinType):
    """Map the FASTA records to the chain ids required by the protein type.

    Records whose header identifies the chain (H, L, A, B, heavy, light, alpha, beta) are matched by name;
    otherwise the chains are taken in the order they appear, which must be the order of IB_CHAINS."""
    chains = IB_CHAINS[proteinType]
    if len(records) != len(chains):
        raise ImmuneBuilderInputError(
            f'{proteinType} prediction needs exactly {len(chains)} sequence(s) '
            f'({", ".join(chains)}), but the FASTA file contains {len(records)}.')

    assigned, free = {}, list(records)
    for chain in chains:
        for rec in free:
            if _matchesChain(rec[0], chain):
                assigned[chain] = rec
                free.remove(rec)
                break

    if len(assigned) == len(chains):
        return {chain: assigned[chain][1] for chain in chains}
    return {chain: rec[1] for chain, rec in zip(chains, records)}


def checkSequences(chainSeqs):
    errors = []
    for chain, seq in chainSeqs.items():
        bad = sorted(set(seq) - VALID_RESIDUES)
        if not seq:
            errors.append(f'Chain {chain} has an empty sequence.')
        elif bad:
            errors.append(f'Chain {chain} contains non-standard residues: {"".join(bad)}.')
    return errors


def writeChainFasta(chainSeqs, outFile):
    with open(outFile, 'w') as f:
        for chain, seq in chainSeqs.items():
            f.write(f'>{chain}\n{seq}\n')
    return outFile


def renumberPdbConsecutively(pdbFile):
    """Renumber the residues of every chain as 1..N in order of appearance, clearing insertion codes."""
    newLines, lastKey, counters, current = [], None, {}, {}
    with open(pdbFile) as f:
        for line in f:
            body = line.rstrip('\n')
            if body.startswith(('ATOM', 'HETATM', 'ANISOU', 'TER')) and len(body) >= 26:
                chain = body[21]
                key = (chain, body[22:27])
                if not body.startswith('TER') and key != lastKey:
                    counters[chain] = counters.get(chain, 0) + 1
                    current[chain] = counters[chain]
                    lastKey = key
                if chain in current:
                    insertionCode = ' ' if len(body) > 26 else ''
                    body = f'{body[:22]}{current[chain]:>4}{insertionCode}{body[27:]}'
            newLines.append(body + '\n')
    with open(pdbFile, 'w') as f:
        f.writelines(newLines)
    return pdbFile


THREE_TO_ONE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
                'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S',
                'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'}


def readPdbChainSequences(pdbFile):
    """Return {chainId: one-letter sequence} of the residues present in a PDB file."""
    sequences, seen = {}, set()
    with open(pdbFile) as f:
        for line in f:
            if line.startswith('ATOM'):
                key = (line[21], line[22:27])
                if key not in seen:
                    seen.add(key)
                    sequences[line[21]] = sequences.get(line[21], '') + THREE_TO_ONE.get(line[17:20], 'X')
    return sequences


def compareInputAndModel(inputSeqs, modelSeqs):
    """For each input chain, report the input and modelled lengths and the residues left out at each end."""
    report = {}
    for chain, inputSeq in inputSeqs.items():
        modelSeq = modelSeqs.get(chain, '')
        start = inputSeq.find(modelSeq) if modelSeq else -1
        info = {'inputLength': len(inputSeq), 'modelLength': len(modelSeq), 'contiguous': start >= 0,
                'nTerm': '', 'cTerm': ''}
        if start >= 0:
            info['nTerm'] = inputSeq[:start]
            info['cTerm'] = inputSeq[start + len(modelSeq):]
        report[chain] = info
    return report
