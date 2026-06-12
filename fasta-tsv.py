import argparse, os
from Bio import SeqIO

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Convert between FASTA and TSV formats.')
parser.add_argument('-i', '--input', default='', help='Input fasta/tsv file')
parser.add_argument('-o', '--output', default='', help='Output tsv/fasta file')
args = parser.parse_args()

filename = os.path.splitext(args.input)[0]

if args.input.endswith('tsv'):
    input_record = SeqIO.parse(args.input, 'tab')
    SeqIO.write(input_record, args.output if args.output else filename + '.fasta', 'fasta-2line')
if args.input.endswith(('fasta', 'fa')):
    input_record = SeqIO.parse(args.input, 'fasta')
    SeqIO.write(input_record, args.output if args.output else filename + '.tsv', 'tab')
