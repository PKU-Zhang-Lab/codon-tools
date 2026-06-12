import argparse, csv
from Bio import SeqIO, Align
from itertools import combinations

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Compute a pairwise identity matrix from FASTA sequences.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input DNA/protein fasta file')
parser.add_argument('-o', '--output', default='matrix.csv', help='Output identity martrix file')
parser.add_argument('-g', '--gap', action='store_true', help='Include gaps in identity calculation')
args = parser.parse_args()
blastp = Align.PairwiseAligner(scoring='blastp')

input_records = list(SeqIO.parse(args.input, 'fasta'))
id_list = [record.id for record in input_records]
matrix = {id: {id: 100.0} for id in id_list}

for record_row, record_column in combinations(input_records, 2):
    align = blastp.align(record_row.seq.upper(), record_column.seq.upper())
    matches = align[0].counts().identities
    mismatches = align[0].counts().mismatches
    gaps = align[0].counts().gaps
    identity = matches / (matches + mismatches + args.gap * gaps) * 100
    matrix[record_row.id][record_column.id] = identity
    matrix[record_column.id][record_row.id] = identity

with open(args.output, 'w') as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow([''] + id_list)
    for id_row in id_list:
        row = [id_row] + [f'{matrix[id_row].get(id_col):.2f}' for id_col in id_list]
        writer.writerow(row)
