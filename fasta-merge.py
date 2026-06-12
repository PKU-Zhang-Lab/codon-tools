import argparse, os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Merge sequences from files in a directory into a FASTA file.')
parser.add_argument('-i', '--input', default='.', help='Input directory path')
parser.add_argument('-o', '--output', default='seq.fasta', help='Output fasta file')
parser.add_argument('-e', '--extension', default='.seq', help='File extension to merge')
args = parser.parse_args()

records = []

for filename in sorted(os.listdir(args.input)):
    if filename.endswith(args.extension):
        filepath = os.path.join(args.input, filename)
        with open(filepath, 'r') as file:
            lines = [line.strip() for line in file if line.strip()]

        if lines[0].startswith('>'):
            for record in SeqIO.parse(filepath, 'fasta'):
                records.append(record)
        else:
            record_id = os.path.splitext(filename)[0]
            records.append(SeqRecord(Seq(lines[0]), id=record_id, description=''))

SeqIO.write(records, args.output, 'fasta-2line')
