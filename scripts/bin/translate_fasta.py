from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def translate_fasta(input_fasta, output_fasta):
    translated_records = []

    for record in SeqIO.parse(input_fasta, "fasta"):
        # Frame 1 translation (positive strand, starting at position 0)
        protein_seq = record.seq.translate(to_stop=False)
        
        translated_record = SeqRecord(
            protein_seq,
            id=record.id,
            description="Translated from frame 1"
        )
        translated_records.append(translated_record)

    # Write translated sequences to output FASTA
    SeqIO.write(translated_records, output_fasta, "fasta")

if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Translate nucleotide FASTA to protein FASTA (frame 1)")
    parser.add_argument("input_fasta", help="Path to input nucleotide FASTA file")
    parser.add_argument("output_fasta", help="Path to output protein FASTA file")

    args = parser.parse_args()
    translate_fasta(args.input_fasta, args.output_fasta)
