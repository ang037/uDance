from uDance.fasta2dic import fasta2dic
from uDance import strip_copy_suffix
from os import listdir
from os.path import isfile, join, splitext


def count_occupancy(alndir, protein):
    only_files = [f for f in listdir(alndir) if isfile(join(alndir, f)) and not f.startswith('.')]

    num_genes = 0
    occupancy = {}
    for aln in only_files:
        aln_input_file = join(alndir, aln)
        basename = splitext(aln)[0]
        fa_dict = fasta2dic(aln_input_file, protein, False)
        num_genes += 1
        for k in fa_dict.keys():
            # Credit occupancy to the base species name so that multicopy MSA
            # sequences (e.g. SpeciesA_1, SpeciesA_2) correctly increment the
            # occupancy counter for the backbone tree label (SpeciesA).
            base = strip_copy_suffix(k)
            if base in occupancy:
                occupancy[base] += 1
            else:
                occupancy[base] = 1
    return occupancy, num_genes
