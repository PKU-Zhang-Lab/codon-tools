import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Translate DNA FASTA sequences to proteins.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input DNA fasta file')
parser.add_argument('-o', '--output', default='seq_translate.fasta', help='Output protein fasta file')
args = parser.parse_args()

input_DNA_records = SeqIO.parse(args.input, 'fasta')
output_protein_records = []

for record in input_DNA_records:
    protein_seq = record.seq.translate()
    protein_record = SeqRecord(protein_seq, id=record.id, description=record.description)
    output_protein_records.append(protein_record)

SeqIO.write(output_protein_records, args.output, 'fasta-2line')
