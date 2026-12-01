# **************************************************************************
# *
# * Unidad de Bioinformatica of Centro Nacional de Biotecnologia, CSIC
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
