import argparse, random
from io import StringIO
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# Input parameters
parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
         description='Generate shuffled sequences from an aligned DNA/protein FASTA.')
parser.add_argument('-i', '--input', default='seq.fasta', help='Input DNA/protein align fasta file')
parser.add_argument('-o', '--output', default='shuffle.fasta', help='Output DNA/protein fasta file')
parser.add_argument('-l', '--log', default='shuffle.log', help='Output shuffle log file')
parser.add_argument('-m', '--matches', default=15, type=int, 
                    help='Minimum required matches, recommended 15 for DNA, 5 for protein')
parser.add_argument('-n', '--number', default=10, type=int, help='Number of generated sequences')
parser.add_argument('-p', '--probability', default=10, type=float,
                    help='Percentage probability of fragment change')
parser.add_argument('-v', '--verbose', action='store_true', help='Show counts and identities')
args = parser.parse_args()

# Internal parameters
input_records = list(SeqIO.parse(args.input, 'fasta'))
for record in input_records:
    record.seq = record.seq.upper()
    record.matches = 0
output_records = []
log_string = StringIO()

def get_counts(source_sequence, target_sequence):
    matches, mutations, gaps = 0, 0, 0
    for i in range(len(source_sequence)):
        if source_sequence[i] == '-' or target_sequence[i] == '-':
            gaps += 1
        elif source_sequence[i] == target_sequence[i]:
            matches += 1
        else:
            mutations += 1
    return matches, mutations, gaps

# Generate numbers of sequences
for repeat in range(args.number):
    current_record = random.choice(input_records)
    current_fragment = 1
    last_index = 0
    output_sequence = ''
    output_name = 'shuffle_' + str(repeat+1)
    print('>' + output_name, file=log_string)

    # Scan each nucleotide or amino acid
    for index in range(len(input_records[0].seq)):
        # Scan each template sequence
        for record in input_records:
            # Count continuous matches
            if record.seq[index] == current_record.seq[index]:
                record.matches += 1
            else:
                record.matches = 0

            # Change fragment when continuously matching in a certain probability
            if (record.matches >= args.matches and
                random.random() < args.probability / 100 and
                record.seq[last_index:index] != current_record.seq[last_index:index]):
                print(f'Fragment {current_fragment}: {last_index+1} -> {index+1},',
                      current_record.id, file=log_string)
                output_sequence += current_record.seq[last_index:index]
                current_record = record
                current_fragment += 1
                last_index = index
                for rec in input_records:
                    rec.matches = 0

    # Process the last fragment and the whole sequence
    print(f'Fragment {current_fragment}: {last_index+1} -> {index+1},',
          current_record.id + '\n' , file=log_string)
    output_sequence += current_record.seq[last_index:]
    output_record = SeqRecord(output_sequence.replace('-', ''),
                                  output_name, output_name, output_name)
    output_records.append(output_record)

    # Calculate mutations and sequence identity
    if args.verbose:
        for record in input_records:
            record.matches = 0
            matches, mutations, gaps = get_counts(output_sequence, record.seq)
            identity = matches / len(output_sequence) * 100
            print(f'{record.id} identity:  {identity:.2f}%', file=log_string)
            print(f'{record.id} mutations: {mutations}', file=log_string)
            print(f'{record.id} matches:   {matches}', file=log_string)
            print(f'{record.id} gaps:      {gaps}', file=log_string)
        print(file=log_string)

# Write sequence and log file
SeqIO.write(output_records, args.output, 'fasta-2line')
with open(args.log, 'w') as log_file:
    log_file.write(log_string.getvalue())
