import argparse
from Bio import SeqIO, AlignIO

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Remove gaps from FASTA sequences (MSA mode optional).')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input fasta file')
parser.add_argument('-o', '--output', default='seq_ungap.fasta', help='Output fasta file')
parser.add_argument('-m', '--msa', action='store_true',
                    help='Enable MSA mode, ungap based on the first sequence')
args = parser.parse_args()

if not args.msa:
    input_records = SeqIO.parse(args.input, 'fasta')
    output_records = []

    for record in input_records:
        record.seq = record.seq.replace('-', '')
        output_records.append(record)

    SeqIO.write(output_records, args.output, 'fasta-2line')

else:
    align = AlignIO.read(args.input, 'fasta')
    source_sequence = align[0].seq.upper()
    gap_sites = []

    for site in range(align.get_alignment_length()):
        if source_sequence[site] == '-':
            gap_sites.append(site)

    gap_sites.sort(reverse=True)

    for site in gap_sites:
        align = align[:,:site] + align[:,site+1:]

    AlignIO.write(align, args.output, 'fasta')
