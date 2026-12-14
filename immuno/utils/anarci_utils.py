import json

from ..constants import (ANARCI_REGION_NAMES, ANARCI_REGION_LIMITS, ANARCI_REGION_SCHEMES)

DOMAIN_REGION = 'Domain'
CHAIN_FAMILY = {'H': 'H', 'K': 'L', 'L': 'L', 'A': 'T', 'B': 'T', 'G': 'T', 'D': 'T'}


def loadAnarciResults(jsonFile):
    with open(jsonFile) as f:
        return json.load(f)


def regionLimits(scheme, chainType):
    family = CHAIN_FAMILY.get(chainType)
    return ANARCI_REGION_LIMITS.get(scheme, {}).get(family)


def positionLabel(residue):
    return '{}{}'.format(residue['pos'], residue['ins'])


def mapResiduesToRegions(domain, scheme):
    """ Returns {sequence index: region name} for the residues of a numbered domain, or None if the scheme
    has no region definition for this chain type. """
    limits = regionLimits(scheme, domain['chainType'])
    if not limits:
        return None
    regions = {}
    for res in domain['residues']:
        if res['idx'] is None:
            continue
        for name, (lo, hi) in zip(ANARCI_REGION_NAMES, limits):
            if lo <= res['pos'] <= hi:
                regions[res['idx']] = name
                break
    return regions


def getRegionsOfDomain(domain, scheme, regionDomain=None):
    """ Splits a numbered domain into FR1, CDR1, FR2, CDR2, FR3, CDR3 and FR4.
    regionDomain is the same domain numbered with a scheme that has region definitions (used for AHo / Wolfguy).
    Each region is {name, sequence, start, end (1-based, inclusive, on the input sequence), first, last
    (numbering labels in the chosen scheme)}. """
    regionScheme = scheme if scheme in ANARCI_REGION_SCHEMES else 'imgt'
    idxToRegion = mapResiduesToRegions(regionDomain or domain, regionScheme)
    if idxToRegion is None:
        return []

    regions = []
    for name in ANARCI_REGION_NAMES:
        residues = [r for r in domain['residues'] if r['idx'] is not None and idxToRegion.get(r['idx']) == name]
        if residues:
            regions.append(makeRegion(name, residues))
    return regions


def makeRegion(name, residues):
    return {'name': name, 'sequence': ''.join(r['aa'] for r in residues),
            'start': residues[0]['idx'] + 1, 'end': residues[-1]['idx'] + 1,
            'first': positionLabel(residues[0]), 'last': positionLabel(residues[-1])}


def getWholeDomain(domain):
    residues = [r for r in domain['residues'] if r['idx'] is not None]
    return makeRegion(DOMAIN_REGION, residues) if residues else None


def getNotNumbered(entry, domain):
    """ Residues of the input sequence outside the numbered domain: (N-terminal, C-terminal) strings. """
    seq = entry['sequence']
    return seq[:domain['seqStart']], seq[domain['seqEnd'] + 1:]
