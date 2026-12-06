from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import SeqIO


# load sequences from the fasta file
sequences = list(SeqIO.parse("representative_sequences.fasta", "fasta"))

# print
print("Number of sequences", len(sequences))

# remove alignment gaps
for record in sequences:
    record.seq = Seq(str(record.seq).replace("-", ""))

# loop over each sequence and translate
for i in sequences:
    aa = i.seq.translate(table=11)
    print(i.id, aa)

# longest orf in 3 reading frames
for record in sequences:
    record.seq = Seq(str(record.seq).replace("-", ""))

# loop over each of the sequences and translate
for i in sequences:
    aa = i.seq.translate(table=11)
    print(i.id, aa)

# longest orf across 3 reading frames

aa_sequences = []  # list to store the output of the amino acid seqrecord objects

for record in sequences:
    dna_seq = record.seq  # nucelotide sequence from fasta

    best_orf = ""  # will store th longest orf from the records
    best_frame = None  # will store the frame that contains the longest orf

    # translate the sequence in 3 reading frames
    for frame in range(3):
        # translate the starting from the frame and keep the stop codons
        protein = dna_seq[frame:].translate(table = 11,to_stop=False)

        # split the translation into fragments with the help of stop codons
        # each fragement becomes a potential orf
        fragments = str(protein).split("*")

        # find the longest orf in the frame
        longest_in_frame = max(fragments, key=len)

        # in the case that the orf is longer than the one we have seen storing it is the best option
        if len(longest_in_frame) > len(best_orf):
            best_orf = longest_in_frame
            best_frame = frame

    # convert the longest orf into a seq object
    best_protein = Seq(best_orf)

    # extract the species name from fasta description
    start = record.description.find("[organism") + len("[organism")
    end = record.description.find("]", start)
    latin_name = record.description[start:end].replace(
        " ", "_")  # replaces space with underscore

    # create a new seqrecord to contain the longest orf for the sequence
    aa_record = SeqRecord(
        best_protein,
        id=record.id,  # keeps the same FASTA ID
        name=latin_name,  # stores the species name
        description=record.description,  # preserve the full original header
        annotations={
            "type": "longest ORF",
            "frame": best_frame  # the reading frame from which the ORF came from
        }
    )

    aa_sequences.append(aa_record)  # adds to the output list

# write all the translated longest-ORF sequence to FASTA file
SeqIO.write(aa_sequences, "translated.fas", "fasta")

for rec in aa_sequences:
    print(">" + rec.id)
    print(str(rec.seq).replace("*", ""))