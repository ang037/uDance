#!/usr/bin/env python3
"""
Split a concatenated placement alignment into backbone.fa and query.fa,
with multicopy backbone support.

Backbone sequences are identified by stripping the _N suffix from their name
and checking whether the base name is a backbone tree tip.  One representative
copy is chosen per backbone species (lowest integer suffix wins; an exact
single-copy match is preferred over any suffixed copy).  The representative is
written to backbone.fa under the species name so that it matches the backbone
tree exactly.  All remaining sequences (query taxa) are written to query.fa.
"""
import argparse
import gzip
import sys

# strip_copy_suffix is defined in uDance/__init__.py but this script may also
# be called as a plain subprocess, so we inline the same logic here.
def strip_copy_suffix(name):
    idx = name.rfind('_')
    if idx != -1 and name[idx + 1:].isdigit():
        return name[:idx]
    return name


def read_fasta(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        name = None
        buf = []
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(buf)
                name = line[1:]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            yield name, ''.join(buf)


def get_backbone_labels(tree_path):
    import treeswift as ts
    with open(tree_path) as fh:
        nwk = fh.read()
    return set(ts.read_tree_newick(nwk).labels(internal=False))


def copy_sort_key(copy_name, base):
    """Sort key: exact match (no suffix) sorts first, then by integer suffix."""
    if copy_name == base:
        return -1
    suffix = copy_name[len(base) + 1:]
    try:
        return int(suffix)
    except ValueError:
        return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',        required=True,
                        help='Concatenated alignment (.fa or .fa.gz)')
    parser.add_argument('--tree',         required=True,
                        help='Backbone species tree (newick, single-copy tips)')
    parser.add_argument('--backbone-out', required=True,
                        help='Output backbone FASTA (single-copy, species names)')
    parser.add_argument('--query-out',    required=True,
                        help='Output query FASTA (non-backbone sequences)')
    args = parser.parse_args()

    backbone_labels = get_backbone_labels(args.tree)

    # Collect all sequences into two buckets.
    backbone_copies = {}   # species_name -> [(copy_name, seq), ...]
    queries         = []   # [(name, seq), ...]

    for name, seq in read_fasta(args.input):
        base = strip_copy_suffix(name)
        if name in backbone_labels:
            # Exact single-copy match.
            backbone_copies.setdefault(name, []).append((name, seq))
        elif base in backbone_labels:
            # Multicopy sequence whose base name is a backbone species.
            backbone_copies.setdefault(base, []).append((name, seq))
        else:
            queries.append((name, seq))

    # Write backbone.fa — one sequence per backbone species, renamed to species
    # name so it matches the backbone tree exactly.
    with open(args.backbone_out, 'w') as bb_fh:
        for species in sorted(backbone_labels):
            if species not in backbone_copies:
                continue
            copies = sorted(backbone_copies[species],
                            key=lambda item: copy_sort_key(item[0], species))
            best_name, best_seq = copies[0]
            bb_fh.write('>%s\n%s\n' % (species, best_seq))

    # Write query.fa — everything that is not a backbone copy.
    with open(args.query_out, 'w') as q_fh:
        for name, seq in queries:
            q_fh.write('>%s\n%s\n' % (name, seq))

    n_bb  = sum(1 for s in backbone_labels if s in backbone_copies)
    n_q   = len(queries)
    print('split_placement_fasta: %d backbone species, %d query sequences'
          % (n_bb, n_q), file=sys.stderr)


if __name__ == '__main__':
    main()
