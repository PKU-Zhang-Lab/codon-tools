import argparse, csv, re
from io import StringIO
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqRecord import SeqRecord
from Bio.Restriction import RestrictionBatch

# Input parameters
parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Generate DNA shuffling templates from a reference and protein targets.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input sequence fasta file, '
                    'the first sequence is the reference DNA, and others are target proteins')
parser.add_argument('-o', '--output', default='DNA_templates.fasta', help='Output DNA fasta file')
parser.add_argument('-l', '--log', default='DNA_templates.log', help='Output mutation log file')
parser.add_argument('-r', '--organism', default='E.coli', help='Target expression organism, '
                    'including B.subtilis, C.elegans, D.melanogaster, E.coli, G.gallus, '
                    'H.sapiens, M.musculus, S.cerevisiae')
parser.add_argument('-t', '--iterations', default=6, type=int, help='Iterations for codon '
                    'optimization, set to 0 to disable for maximum sequence identity')
parser.add_argument('-u', '--usage', default=0.1, type=float,
                    help='Minimum codon usage frequency to avoid rare codons')
parser.add_argument('-g', '--gc', default='0.2-0.8', help='GC content range')
parser.add_argument('-w', '--window', default=21, type=int, help='GC window length')
parser.add_argument('-e', '--enzyme', help='Avoid enzyme names, comma separated',
                    default='BamHI,BsaI,EcoRI,HindIII,KpnI,NcoI,NdeI,NheI,SacI,SalI,SpeI,XhoI')
parser.add_argument('-c', '--consecutive', default=6, type=int,
                    help='Number of consecutive bases to avoid')
parser.add_argument('-p', '--primers', default='', help='Primers for checking, comma separated')
parser.add_argument('-v', '--verbose', action='store_true', help='Show all of mutations')
args = parser.parse_args()

# Internal parameters
input_records = SeqIO.parse(args.input, 'fasta')
avoid_enzymes = args.enzyme.split(',')
check_primers = args.primers.split(',')
gc_min, gc_max = map(float, args.gc.split('-'))
log_string = StringIO()

DNA_source_record = next(input_records)
DNA_output_records = [DNA_source_record]
DNA_source_sequence = DNA_source_record.seq.upper()
protein_source_sequence = DNA_source_sequence.translate()
blastp = Align.PairwiseAligner(scoring='blastp')
blastn = Align.PairwiseAligner(scoring='blastn')

# Enzyme and consecutive patterns
bases = ['A', 'T', 'C', 'G']
avoid_patterns = {}

if any(avoid_enzymes):
    for enzyme in RestrictionBatch(avoid_enzymes):
        avoid_patterns[str(enzyme)] = enzyme.site
        reverse_complement = Seq(enzyme.site).reverse_complement()
        if reverse_complement != enzyme.site:
            avoid_patterns[str(enzyme) + '_as'] = str(reverse_complement)

if args.consecutive > 3:
    for base in bases:
        avoid_patterns[base * args.consecutive] = base * args.consecutive

# Convert data to dictionary
csv_data = '''\
aa,codon,B.subtilis,C.elegans,D.melanogaster,E.coli,G.gallus,H.sapiens,M.musculus,S.cerevisiae
*,TAA,0.61,0.43,0.41,0.64,0.32,0.30,0.28,0.47
*,TAG,0.15,0.18,0.33,0.07,0.20,0.24,0.23,0.23
*,TGA,0.24,0.39,0.25,0.29,0.47,0.47,0.49,0.30
A,GCA,0.28,0.31,0.17,0.21,0.26,0.23,0.23,0.29
A,GCC,0.22,0.20,0.45,0.27,0.32,0.40,0.38,0.22
A,GCG,0.26,0.13,0.19,0.36,0.13,0.11,0.09,0.11
A,GCT,0.24,0.36,0.19,0.16,0.29,0.27,0.29,0.38
C,TGC,0.54,0.45,0.71,0.56,0.60,0.54,0.52,0.37
C,TGT,0.46,0.55,0.29,0.44,0.40,0.46,0.48,0.63
D,GAC,0.36,0.32,0.47,0.37,0.50,0.54,0.55,0.35
D,GAT,0.64,0.68,0.53,0.63,0.50,0.46,0.45,0.65
E,GAA,0.68,0.62,0.33,0.69,0.43,0.42,0.41,0.70
E,GAG,0.32,0.38,0.67,0.31,0.57,0.58,0.59,0.30
F,TTC,0.32,0.51,0.62,0.43,0.55,0.54,0.56,0.41
F,TTT,0.68,0.49,0.38,0.57,0.45,0.46,0.44,0.59
G,GGA,0.31,0.59,0.29,0.11,0.27,0.25,0.26,0.22
G,GGC,0.34,0.12,0.43,0.41,0.31,0.34,0.33,0.19
G,GGG,0.16,0.08,0.07,0.15,0.25,0.25,0.23,0.12
G,GGT,0.19,0.20,0.21,0.34,0.18,0.16,0.18,0.47
H,CAC,0.32,0.39,0.60,0.43,0.60,0.58,0.59,0.36
H,CAT,0.68,0.61,0.40,0.57,0.40,0.42,0.41,0.64
I,ATA,0.13,0.16,0.19,0.07,0.18,0.17,0.16,0.27
I,ATC,0.37,0.31,0.47,0.42,0.46,0.47,0.50,0.26
I,ATT,0.49,0.53,0.34,0.51,0.35,0.36,0.34,0.46
K,AAA,0.70,0.59,0.30,0.76,0.44,0.43,0.39,0.58
K,AAG,0.30,0.41,0.70,0.24,0.56,0.57,0.61,0.42
L,CTA,0.05,0.09,0.09,0.04,0.06,0.07,0.08,0.14
L,CTC,0.11,0.17,0.15,0.10,0.18,0.20,0.20,0.06
L,CTG,0.24,0.14,0.43,0.50,0.41,0.40,0.39,0.11
L,CTT,0.23,0.25,0.10,0.10,0.13,0.13,0.13,0.13
L,TTA,0.21,0.11,0.05,0.13,0.08,0.08,0.07,0.28
L,TTG,0.16,0.23,0.18,0.13,0.13,0.13,0.13,0.29
M,ATG,1.00,1.00,1.00,1.00,1.00,1.00,1.00,1.00
N,AAC,0.44,0.38,0.56,0.55,0.57,0.53,0.57,0.41
N,AAT,0.56,0.62,0.44,0.45,0.43,0.47,0.43,0.59
P,CCA,0.19,0.53,0.25,0.19,0.28,0.28,0.29,0.42
P,CCC,0.09,0.09,0.33,0.12,0.30,0.32,0.30,0.15
P,CCG,0.44,0.20,0.29,0.53,0.14,0.11,0.10,0.12
P,CCT,0.28,0.18,0.13,0.16,0.27,0.29,0.31,0.31
Q,CAA,0.52,0.66,0.30,0.35,0.27,0.27,0.26,0.69
Q,CAG,0.48,0.34,0.70,0.65,0.73,0.73,0.74,0.31
R,AGA,0.25,0.29,0.09,0.04,0.22,0.21,0.22,0.48
R,AGG,0.10,0.08,0.11,0.02,0.21,0.21,0.22,0.21
R,CGA,0.10,0.23,0.15,0.06,0.10,0.11,0.12,0.07
R,CGC,0.20,0.10,0.33,0.40,0.19,0.18,0.17,0.06
R,CGG,0.17,0.09,0.15,0.10,0.18,0.20,0.19,0.04
R,CGT,0.18,0.21,0.16,0.38,0.10,0.08,0.08,0.14
S,AGC,0.23,0.10,0.25,0.28,0.26,0.24,0.24,0.11
S,AGT,0.11,0.15,0.14,0.15,0.14,0.15,0.15,0.16
S,TCA,0.23,0.26,0.09,0.12,0.15,0.15,0.14,0.21
S,TCC,0.13,0.13,0.24,0.15,0.20,0.22,0.22,0.16
S,TCG,0.10,0.15,0.20,0.15,0.07,0.05,0.05,0.10
S,TCT,0.20,0.21,0.08,0.15,0.18,0.19,0.20,0.26
T,ACA,0.40,0.34,0.20,0.13,0.30,0.28,0.29,0.30
T,ACC,0.17,0.18,0.38,0.44,0.31,0.36,0.35,0.22
T,ACG,0.27,0.15,0.26,0.27,0.14,0.11,0.10,0.14
T,ACT,0.16,0.32,0.17,0.16,0.25,0.25,0.25,0.35
V,GTA,0.20,0.16,0.11,0.15,0.12,0.12,0.12,0.21
V,GTC,0.26,0.22,0.24,0.22,0.22,0.24,0.25,0.21
V,GTG,0.26,0.23,0.47,0.37,0.45,0.46,0.46,0.19
V,GTT,0.28,0.39,0.19,0.26,0.21,0.18,0.17,0.39
W,TGG,1.00,1.00,1.00,1.00,1.00,1.00,1.00,1.00
Y,TAC,0.35,0.44,0.63,0.43,0.60,0.56,0.57,0.44
Y,TAT,0.65,0.56,0.37,0.57,0.40,0.44,0.43,0.56
'''
standard_genetic_code, codon_usage_table = {}, {}
csvreader = csv.DictReader(StringIO(csv_data))
for row in csvreader:
    standard_genetic_code[row['codon']] = row['aa']
    codon_usage_table[row['codon']] = float(row[args.organism])

# Get codon functions
def get_max_usage_codon(protein_target_aa):
    '''Find a codon with max usage in the target organism.'''

    codon_use = {codon:codon_usage_table[codon]
                 for codon in standard_genetic_code
                 if standard_genetic_code[codon] == protein_target_aa}

    DNA_target_codon = max(codon_use, key = codon_use.get)

    return DNA_target_codon

def get_min_mutation_codon(DNA_source_codon, protein_target_aa):
    '''Find a synonymous codon with minium mutations, except rare codons.'''

    codon_mutations = {codon:sum(codon[i] != DNA_source_codon[i] for i in range(len(codon)))
                       for codon in standard_genetic_code
                       if standard_genetic_code[codon] == protein_target_aa
                       and codon_usage_table[codon] >= args.usage}

    codon_mutations_min = {codon:mutations for codon,mutations in codon_mutations.items()
                           if mutations == min(codon_mutations.values())}

    codon_mutations_use = {codon:codon_usage_table[codon] for codon in codon_mutations_min}
    DNA_target_codon = max(codon_mutations_use, key = codon_mutations_use.get)

    return DNA_target_codon

def get_target_gc_codons(DNA_source_codon, increase=False):
    '''Find synonymous codons with target GC contents, including the source codon.'''

    codons = [codon for codon in standard_genetic_code
              if standard_genetic_code[codon] == standard_genetic_code[DNA_source_codon]
              and codon_usage_table[codon] >= args.usage
              and (gc_fraction(codon) > gc_fraction(DNA_source_codon) if increase
              else gc_fraction(codon) < gc_fraction(DNA_source_codon))]

    return codons + [DNA_source_codon]

def get_other_codons(DNA_source_codon):
    '''Find other synonymous codons, except rare codons.'''

    codons = [codon for codon in standard_genetic_code
              if standard_genetic_code[codon] == standard_genetic_code[DNA_source_codon]
              and codon_usage_table[codon] >= args.usage and codon != DNA_source_codon]

    return codons

# Modify sequence functions
def replace_rare_codons(DNA_target_sequence, min_usage):
    '''Replace rare codons in the sequence.'''

    for index in range(0, len(DNA_target_sequence), 3):
        DNA_source_codon = DNA_target_sequence[index:index+3]
        if codon_usage_table[DNA_source_codon] < min_usage:
            DNA_target_codon = get_max_usage_codon(standard_genetic_code[DNA_source_codon])
            DNA_target_sequence = (DNA_target_sequence[:index] + 
                                   DNA_target_codon + DNA_target_sequence[index+3:])
            if args.verbose:
                print(index+1, DNA_source_codon, '-->', DNA_target_codon, file=log_string)

    return DNA_target_sequence

def adjust_gc_content(DNA_target_sequence, gc_min, gc_max, gc_window):
    '''Adjust GC content in the sequence.'''

    for index in range(len(DNA_target_sequence) - gc_window, -1, -3):
        DNA_segment = DNA_target_sequence[index : index + gc_window]
        if gc_min <= gc_fraction(DNA_segment) <= gc_max:
            continue
        gc_percent = int(100 * gc_fraction(DNA_segment))
        if args.verbose:
            print(index+1, DNA_segment, 'GC=' + str(gc_percent) + '%', file=log_string)

        for i in range(0, len(DNA_segment), 3):
            DNA_source_codon = DNA_segment[i:i+3]
            gc_content = gc_fraction(DNA_segment)

            if gc_min <= gc_content <= gc_max:
                break
            if gc_content < gc_min:
                DNA_target_codon = get_target_gc_codons(DNA_source_codon, increase=True)[0]
            if gc_content > gc_max:
                DNA_target_codon = get_target_gc_codons(DNA_source_codon, increase=False)[0]

            DNA_segment = DNA_segment[:i] + DNA_target_codon + DNA_segment[i+3:]

            if args.verbose and DNA_target_codon != DNA_source_codon:
                print(index+i+1, DNA_source_codon, '-->', DNA_target_codon, file=log_string)

        DNA_target_sequence = (DNA_target_sequence[:index] + DNA_segment +
                               DNA_target_sequence[index + gc_window:])

    return DNA_target_sequence

def replace_pattern(DNA_target_sequence, name, pattern, index):
    '''Replace an avoid pattern in the sequence, otherwise return the source sequence.'''

    index_orf = index - index % 3
    for offset in range(0, len(pattern)+2, 3):
        start = index_orf + offset
        end = index_orf + offset + 3
        DNA_source_codon = DNA_target_sequence[start:end]

        for DNA_target_codon in get_other_codons(DNA_source_codon):
            candidate = (DNA_target_sequence[:start] +
                         DNA_target_codon + DNA_target_sequence[end:])

            if pattern in candidate[index:index + len(pattern)]:
                continue

            if args.verbose:
                print(index+1, name, file=log_string)
                print(start+1, DNA_source_codon, '-->', DNA_target_codon, file=log_string)

            return candidate

    return DNA_target_sequence

# Processing sequences
for protein_target_record in input_records:
    print('>' + protein_target_record.name, file=log_string)

    # Align protein sequences
    protein_target_sequence = protein_target_record.seq.upper()
    protein_align = blastp.align(protein_source_sequence, protein_target_sequence)
    protein_source_seqalign = protein_align[0][0]
    protein_target_seqalign = protein_align[0][1]
    if args.verbose:
        print(protein_align[0], file=log_string)

    # Align DNA source sequence
    DNA_source_seqalign = DNA_source_sequence
    DNA_target_seqalign = ''
    for aa in range(len(protein_source_seqalign)):
        if protein_source_seqalign[aa] == '-':
            DNA_source_seqalign = DNA_source_seqalign[:3*aa] + '---' + DNA_source_seqalign[3*aa:]

    # Iteration of single target aa
    for aa in range(len(protein_target_seqalign)):
        protein_source_aa = protein_source_seqalign[aa]
        protein_target_aa = protein_target_seqalign[aa]
        DNA_source_codon = DNA_source_seqalign[3*aa:3*aa+3]
        DNA_target_codon = ''

        # Get target codon under 4 conditions
        if protein_target_aa == protein_source_aa:
            DNA_target_codon = DNA_source_codon

        elif protein_source_aa == '-':
            DNA_target_codon = get_max_usage_codon(protein_target_aa)

        elif protein_target_aa == '-':
            DNA_target_codon = '---'

        else:
            DNA_target_codon = get_min_mutation_codon(DNA_source_codon, protein_target_aa)

        if args.verbose and DNA_target_codon != DNA_source_codon:
            print(3*aa+1, DNA_source_codon, '-->', DNA_target_codon, file=log_string)

        DNA_target_seqalign = DNA_target_seqalign + DNA_target_codon

    DNA_target_sequence = DNA_target_seqalign.replace('-', '')

    # Iterative codon optimization
    for iteration in range(args.iterations):
        DNA_target_sequence = replace_rare_codons(DNA_target_sequence, args.usage)
        DNA_target_sequence = adjust_gc_content(DNA_target_sequence, gc_min, gc_max, args.window)

        # Replace enzyme and consecutive patterns
        for name, pattern in avoid_patterns.items():
            matches = re.finditer(pattern, str(DNA_target_sequence))
            for match in matches:
                index = match.start()
                DNA_target_sequence = replace_pattern(DNA_target_sequence, name, pattern, index)

    # Check GC contents
    for index in range(0, len(DNA_target_sequence) - args.window, 3):
        DNA_segment = DNA_target_sequence[index : index + args.window]
        if gc_min <= gc_fraction(DNA_segment) <= gc_max:
            continue
        gc_percent = int(100 * gc_fraction(DNA_segment))
        print(index+1, DNA_segment, 'GC=' + str(gc_percent) + '% still exist', file=log_string)

    # Check remaining patterns
    for name, pattern in avoid_patterns.items():
        matches = re.finditer(pattern, str(DNA_target_sequence))
        for match in matches:
            print(match.start()+1, name, 'still exist', file=log_string)

    # Show sequence identity and counts
    protein_align = blastp.align(protein_source_sequence, protein_target_sequence)
    DNA_align = blastn.align(DNA_source_sequence, DNA_target_sequence)
    protein_counts = protein_align[0].counts()
    DNA_counts = DNA_align[0].counts()
    protein_identity = protein_counts.identities / len(protein_align[0][0]) * 100
    DNA_identity = DNA_counts.identities / len(DNA_align[0][0]) * 100
    print(f'Protein identity:  {protein_identity:.2f}%', file=log_string)
    print(f'    DNA identity:  {DNA_identity:.2f}%', file=log_string)
    print(f'Protein mutations: {protein_counts.mismatches}', file=log_string)
    print(f'    DNA mutations: {DNA_counts.mismatches}', file=log_string)
    print(f'Protein matches:   {protein_counts.identities}', file=log_string)
    print(f'    DNA matches:   {DNA_counts.identities}', file=log_string)
    print(f'Protein gaps:      {protein_counts.gaps}', file=log_string)
    print(f'    DNA gaps:      {DNA_counts.gaps}\n', file=log_string)

    # Check non-specific binding of PCR primers
    if any(check_primers):
        blastn.mode = 'local'
        for primer in check_primers:
            align = blastn.align(DNA_target_sequence, primer.upper())
            matches = align[0].counts().identities
            print(f'Primer binding:\n{align[0]}'
                  f'Matches: {matches} / {len(primer)}\n', file=log_string)
        blastn.mode = 'global'

    DNA_target_record = SeqRecord(DNA_target_sequence, protein_target_record.id,
                                  protein_target_record.name, protein_target_record.description)
    DNA_output_records.append(DNA_target_record)

# Write sequence and log file
SeqIO.write(DNA_output_records, args.output, 'fasta-2line')
with open(args.log, 'w') as log_file:
    log_file.write(log_string.getvalue())
