import argparse
import json
import sys

from anarci import anarci, all_species


def readFasta(path):
    records, name, seq = [], None, []
    with open(path) as f:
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
        ins = ins.strip()
        if aa == '-':
            residues.append({'pos': pos, 'ins': ins, 'aa': '-', 'idx': None})
        else:
            residues.append({'pos': pos, 'ins': ins, 'aa': aa, 'idx': idx})
            idx += 1
    return residues


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--scheme', default='imgt')
    parser.add_argument('--allow', nargs='+', default=['H', 'K', 'L', 'A', 'B', 'G', 'D'])
    parser.add_argument('--assign_germline', action='store_true')
    parser.add_argument('--species', nargs='*', default=['human', 'mouse'])
    parser.add_argument('--bit_score_threshold', type=float, default=80)
    parser.add_argument('--ncpu', type=int, default=1)
    parser.add_argument('--hit_table', default=None)
    args = parser.parse_args()

    for sp in args.species:
        if sp not in all_species:
            sys.exit('Unknown species: {}'.format(sp))

    sequences = readFasta(args.fasta)
    numbering, details, hitTables = anarci(
        sequences, scheme=args.scheme, output=False, allow=set(args.allow), ncpu=args.ncpu,
        assign_germline=args.assign_germline, allowed_species=args.species,
        bit_score_threshold=args.bit_score_threshold)

    result = []
    for (name, seq), nums, dets in zip(sequences, numbering, details):
        entry = {'name': name, 'sequence': seq, 'domains': []}
        for dom, det in zip(nums or [], dets or []):
            numList, start, end = dom
            germ = det.get('germlines') or {}
            vg, jg = germ.get('v_gene'), germ.get('j_gene')
            entry['domains'].append({
                'chainType': det.get('chain_type'), 'species': det.get('species'),
                'evalue': det.get('evalue'), 'score': det.get('bitscore'),
                'queryStart': det.get('query_start'), 'queryEnd': det.get('query_end'),
                'seqStart': start, 'seqEnd': end,
                'vGene': vg[0][1] if vg else None, 'vSpecies': vg[0][0] if vg else None,
                'vIdentity': vg[1] if vg else None,
                'jGene': jg[0][1] if jg else None, 'jSpecies': jg[0][0] if jg else None,
                'jIdentity': jg[1] if jg else None,
                'residues': residueList(numList, start)})
        result.append(entry)

    with open(args.out, 'w') as f:
        json.dump(result, f, indent=1)

    if args.hit_table:
        with open(args.hit_table, 'w') as f:
            for (name, _), table in zip(sequences, hitTables):
                f.write('# {}\n'.format(name))
                for row in table or []:
                    f.write('\t'.join(str(x) for x in row) + '\n')


if __name__ == '__main__':
    main()
