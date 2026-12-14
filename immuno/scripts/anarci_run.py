import argparse
import json

from anarci import anarci, all_species

DEFAULT_CHAINS = ['H', 'K', 'L', 'A', 'B', 'G', 'D']
INPUT_FASTA = 'input.fasta'
OUTPUT_FILES = {'numbering': 'anarci_numbering.json', 'imgt': 'anarci_imgt.json'}
HIT_TABLE_FILE = 'anarci_hits.txt'


def readFasta():
    records, name, seq = [], None, []
    with open(INPUT_FASTA) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    records.append((name, ''.join(seq)))
                name, seq = line[1:].strip(), []
            elif line:
                seq.append(line)
    if name is not None:
        records.append((name, ''.join(seq)))
    return records


def residueList(numbering, start):
    residues, idx = [], start
    for (pos, ins), aa in numbering:
        if aa == '-':
            residues.append({'pos': pos, 'ins': ins.strip(), 'aa': '-', 'idx': None})
        else:
            residues.append({'pos': pos, 'ins': ins.strip(), 'aa': aa, 'idx': idx})
            idx += 1
    return residues


def germlineInfo(germlines, key, prefix):
    gene = (germlines or {}).get(key)
    if not gene:
        return {prefix + 'Gene': None, prefix + 'Species': None, prefix + 'Identity': None}
    return {prefix + 'Gene': gene[0][1], prefix + 'Species': gene[0][0], prefix + 'Identity': gene[1]}


def domainEntry(domain, details):
    numList, start, end = domain
    entry = {'chainType': details.get('chain_type'), 'species': details.get('species'),
             'evalue': details.get('evalue'), 'score': details.get('bitscore'),
             'queryStart': details.get('query_start'), 'queryEnd': details.get('query_end'),
             'seqStart': start, 'seqEnd': end, 'residues': residueList(numList, start)}
    germlines = details.get('germlines')
    entry.update(germlineInfo(germlines, 'v_gene', 'v'))
    entry.update(germlineInfo(germlines, 'j_gene', 'j'))
    return entry


def buildResult(sequences, numbering, details):
    result = []
    for (name, seq), nums, dets in zip(sequences, numbering, details):
        domains = [domainEntry(dom, det) for dom, det in zip(nums or [], dets or [])]
        result.append({'name': name, 'sequence': seq, 'domains': domains})
    return result


def writeHitTable(sequences, hitTables):
    with open(HIT_TABLE_FILE, 'w') as f:
        for (name, _), table in zip(sequences, hitTables):
            f.write('# {}\n'.format(name))
            for row in table or []:
                f.write('\t'.join(str(x) for x in row) + '\n')


def parseArgs():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', choices=sorted(OUTPUT_FILES), default='numbering')
    parser.add_argument('--scheme', default='imgt')
    parser.add_argument('--allow', nargs='+', default=DEFAULT_CHAINS, choices=DEFAULT_CHAINS)
    parser.add_argument('--assign_germline', action='store_true')
    parser.add_argument('--species', nargs='*', default=['human', 'mouse'], choices=sorted(all_species))
    parser.add_argument('--bit_score_threshold', type=float, default=80)
    parser.add_argument('--ncpu', type=int, default=1)
    parser.add_argument('--hit_table', action='store_true')
    return parser.parse_args()


def main():
    args = parseArgs()
    sequences = readFasta()
    numbering, details, hitTables = anarci(
        sequences, scheme=args.scheme, output=False, allow=set(args.allow), ncpu=args.ncpu,
        assign_germline=args.assign_germline, allowed_species=args.species,
        bit_score_threshold=args.bit_score_threshold)

    with open(OUTPUT_FILES[args.output], 'w') as f:
        json.dump(buildResult(sequences, numbering, details), f, indent=1)

    if args.hit_table:
        writeHitTable(sequences, hitTables)


if __name__ == '__main__':
    main()
