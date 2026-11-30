#!/usr/bin/env python3
"""
Script to extract codons from nucleotide sequences that correspond to amino acid sequences.
Matches amino acid sequences to their corresponding coding sequences within gene sequences.
"""

from Bio import SeqIO
from Bio.Seq import Seq
import argparse
import sys

def read_fasta(filename):
    """Read sequences from a FASTA file and return as dictionary."""
    sequences = {}
    try:
        with open(filename, 'r') as file:
            for record in SeqIO.parse(file, 'fasta'):
                sequences[record.id] = str(record.seq)
    except FileNotFoundError:
        print(f"Error: File {filename} not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error reading {filename}: {e}")
        sys.exit(1)
    
    return sequences

def translate_dna(dna_seq):
    """Translate DNA sequence to amino acids."""
    return str(Seq(dna_seq).translate())

def find_coding_sequence_with_splicing(gene_seq, target_aa_seq):
    """
    Find coding sequence that may be split across exons (with introns removed).
    This function attempts to find the AA sequence by trying different combinations
    of removing potential intron sequences.
    """
    gene_seq = gene_seq.upper()
    target_aa_seq = target_aa_seq.upper().replace('*', '')
    
    if len(target_aa_seq) == 0:
        return None, None, None, None
    
    # First try the standard approach (no splicing)
    result = find_coding_sequence_standard(gene_seq, target_aa_seq)
    if result[0] is not None:
        return result
    
    # If standard approach fails, try to identify and remove introns
    # Look for patterns that suggest exon-intron boundaries
    
    # Try different splicing strategies
    for strand in [1, -1]:
        if strand == -1:
            search_seq = str(Seq(gene_seq).reverse_complement())
        else:
            search_seq = gene_seq
            
        # Strategy 1: Remove lowercase sequences (common convention for introns)
        spliced_seq = remove_lowercase_introns(search_seq)
        result = find_coding_sequence_standard(spliced_seq, target_aa_seq)
        if result[0] is not None:
            # Map back to original sequence coordinates
            return result[0], strand, result[2], result[3]
        
        # Strategy 2: Progressive exon finding
        result = find_exons_progressive(search_seq, target_aa_seq)
        if result[0] is not None:
            return result[0], strand, result[2], result[3]
    
    return None, None, None, None

def remove_lowercase_introns(sequence):
    """Remove lowercase sequences which often represent introns."""
    result = ""
    for char in sequence:
        if char.isupper() or char not in 'ATGCatgc':
            result += char.upper()
    return result

def find_exons_progressive(gene_seq, target_aa_seq):
    """
    Try to find exons by progressively building the coding sequence.
    This attempts to find the amino acid sequence by identifying likely exon boundaries.
    """
    gene_seq = gene_seq.upper()
    
    # Try all reading frames
    for frame in range(3):
        frame_seq = gene_seq[frame:]
        frame_seq = frame_seq[:len(frame_seq) - len(frame_seq) % 3]
        
        if len(frame_seq) < len(target_aa_seq) * 3:
            continue
        
        # Try to find the start of the target sequence
        target_start = target_aa_seq[:min(20, len(target_aa_seq))]  # First 20 AA
        
        for start_pos in range(0, len(frame_seq) - 60, 3):  # Step by codons
            test_seq = frame_seq[start_pos:start_pos + len(target_aa_seq) * 6]  # Allow for introns
            
            if len(test_seq) < len(target_aa_seq) * 3:
                continue
                
            # Try different ways to splice this sequence
            spliced_versions = [
                test_seq,  # No splicing
                remove_lowercase_introns(test_seq),  # Remove lowercase
                remove_potential_introns(test_seq),  # Remove likely introns
            ]
            
            for spliced in spliced_versions:
                if len(spliced) >= len(target_aa_seq) * 3:
                    spliced = spliced[:len(spliced) - len(spliced) % 3]
                    try:
                        translated = str(Seq(spliced).translate())
                        if target_aa_seq in translated:
                            aa_start = translated.find(target_aa_seq)
                            coding_start = aa_start * 3
                            coding_seq = spliced[coding_start:coding_start + len(target_aa_seq) * 3]
                            return coding_seq, 1, frame, aa_start
                    except:
                        continue
    
    return None, None, None, None

def remove_potential_introns(sequence):
    """
    Remove sequences that look like introns based on common patterns.
    This is a heuristic approach.
    """
    import re
    
    # Common intron patterns (this is simplified)
    # Remove sequences between potential splice sites
    
    # Look for GT...AG patterns (common splice sites)
    # This is a very basic approach
    result = sequence
    
    # Remove very long stretches of the same nucleotide (often intronic)
    result = re.sub(r'([ATGC])\1{10,}', '', result)
    
    # Remove sequences that are very AT-rich (common in introns)
    # This is quite aggressive and might remove real coding sequence
    # So we'll be conservative
    
    return result

def find_coding_sequence_standard(gene_seq, target_aa_seq):
    """Standard coding sequence finding (original algorithm)."""
    gene_seq = gene_seq.upper()
    target_aa_seq = target_aa_seq.upper().replace('*', '')
    
    if len(target_aa_seq) == 0:
        return None, None, None, None
    
    # Try all three reading frames
    for frame in range(3):
        frame_seq = gene_seq[frame:]
        frame_seq = frame_seq[:len(frame_seq) - len(frame_seq) % 3]
        
        if len(frame_seq) < len(target_aa_seq) * 3:
            continue
            
        try:
            translated = str(Seq(frame_seq).translate())
            
            # Look for exact match
            aa_start = translated.find(target_aa_seq)
            if aa_start != -1:
                nt_start = aa_start * 3 + frame
                coding_seq = gene_seq[nt_start:nt_start + len(target_aa_seq) * 3]
                return coding_seq, 1, frame, aa_start
                
            # Look for fuzzy match (90% similarity)
            for start_pos in range(len(translated) - len(target_aa_seq) + 1):
                candidate = translated[start_pos:start_pos + len(target_aa_seq)]
                if len(candidate) == len(target_aa_seq):
                    matches = sum(1 for a, b in zip(candidate, target_aa_seq) if a == b)
                    similarity = matches / len(target_aa_seq)
                    
                    if similarity >= 0.9:
                        nt_start = start_pos * 3 + frame
                        coding_seq = gene_seq[nt_start:nt_start + len(target_aa_seq) * 3]
                        return coding_seq, 1, frame, start_pos
        except:
            continue
    
    return None, None, None, None

def find_coding_sequence(gene_seq, target_aa_seq):
    """
    Enhanced function that tries multiple approaches to find coding sequences.
    """
    # First try with potential splicing
    return find_coding_sequence_with_splicing(gene_seq, target_aa_seq)

def extract_codons(coding_seq):
    """Extract individual codons from coding sequence."""
    codons = []
    for i in range(0, len(coding_seq), 3):
        codon = coding_seq[i:i+3]
        if len(codon) == 3:
            codons.append(codon)
    return codons

def match_sequences(aa_sequences, nt_sequences, verbose=True):
    """Match amino acid sequences to their corresponding nucleotide sequences."""
    results = {}
    unmatched = []
    match_details = {}
    
    if verbose:
        print("Processing sequences...")
    
    for aa_id, aa_seq in aa_sequences.items():
        if verbose:
            print(f"Processing {aa_id}...")
        
        # Clean amino acid sequence (remove stop codons represented as *)
        clean_aa_seq = aa_seq.replace('*', '')
        
        found_match = False
        match_info = {'reason': 'unknown', 'attempts': []}
        
        # Since headers should match perfectly, only try exact ID match
        if aa_id in nt_sequences:
            match_info['attempts'].append('exact_id_match')
            coding_seq, strand, frame, aa_start = find_coding_sequence(nt_sequences[aa_id], clean_aa_seq)
            if coding_seq:
                results[aa_id] = {
                    'amino_acid_seq': aa_seq,
                    'coding_seq': coding_seq,
                    'codons': extract_codons(coding_seq),
                    'strand': strand,
                    'frame': frame,
                    'aa_start_pos': aa_start,
                    'matched_nt_id': aa_id
                }
                found_match = True
                match_info['reason'] = 'exact_id_match_success'
            else:
                match_info['reason'] = 'sequence_not_found_in_nt'
                # Store some diagnostic info
                nt_seq = nt_sequences[aa_id]
                match_info['aa_length'] = len(clean_aa_seq)
                match_info['nt_length'] = len(nt_seq)
                match_info['expected_min_nt_length'] = len(clean_aa_seq) * 3
                match_info['length_sufficient'] = len(nt_seq) >= len(clean_aa_seq) * 3
        else:
            match_info['reason'] = 'no_matching_header'
        
        if not found_match:
            unmatched.append(aa_id)
            match_details[aa_id] = match_info
    
    return results, unmatched, match_details

def write_results(results, output_file):
    """Write results to output file."""
    with open(output_file, 'w') as f:
        f.write("# Codon extraction results\n")
        f.write("# Format: >gene_id | strand | frame | aa_start_position\n")
        f.write("# Followed by: amino_acid_sequence\n")
        f.write("# Followed by: coding_nucleotide_sequence\n")
        f.write("# Followed by: space-separated_codons\n\n")
        
        for gene_id, data in results.items():
            strand_symbol = '+' if data['strand'] == 1 else '-'
            f.write(f">{gene_id} | {strand_symbol} | frame_{data['frame']} | aa_pos_{data['aa_start_pos']}\n")
            f.write(f"AA: {data['amino_acid_seq']}\n")
            f.write(f"NT: {data['coding_seq']}\n")
            f.write(f"CODONS: {' '.join(data['codons'])}\n")
            f.write(f"MATCHED_TO: {data['matched_nt_id']}\n\n")

def write_diagnostic_report(unmatched, match_details, aa_sequences, nt_sequences, output_file):
    """Write detailed diagnostic report for unmatched sequences."""
    with open(output_file, 'w') as f:
        f.write("# DIAGNOSTIC REPORT FOR UNMATCHED SEQUENCES\n")
        f.write(f"# Total AA sequences: {len(aa_sequences)}\n")
        f.write(f"# Total NT sequences: {len(nt_sequences)}\n")
        f.write(f"# Unmatched sequences: {len(unmatched)}\n")
        f.write(f"# Success rate: {(len(aa_sequences) - len(unmatched))/len(aa_sequences)*100:.1f}%\n\n")
        
        # Group by failure reason
        reason_groups = {}
        for aa_id in unmatched:
            reason = match_details.get(aa_id, {}).get('reason', 'unknown')
            if reason not in reason_groups:
                reason_groups[reason] = []
            reason_groups[reason].append(aa_id)
        
        f.write("FAILURE REASONS SUMMARY:\n")
        for reason, ids in reason_groups.items():
            f.write(f"  {reason}: {len(ids)} sequences\n")
        f.write("\n")
        
        # Check header matching
        aa_headers = set(aa_sequences.keys())
        nt_headers = set(nt_sequences.keys())
        common_headers = aa_headers & nt_headers
        aa_only = aa_headers - nt_headers
        nt_only = nt_headers - aa_headers
        
        f.write("HEADER MATCHING ANALYSIS:\n")
        f.write(f"  Headers in both files: {len(common_headers)}\n")
        f.write(f"  Headers only in AA file: {len(aa_only)}\n")
        f.write(f"  Headers only in NT file: {len(nt_only)}\n\n")
        
        if aa_only:
            f.write(f"Sample AA-only headers: {list(aa_only)[:10]}\n")
        if nt_only:
            f.write(f"Sample NT-only headers: {list(nt_only)[:10]}\n")
        f.write("\n")
        
        # Length analysis for sequences that should have matched
        f.write("LENGTH ANALYSIS FOR FAILED MATCHES:\n")
        for aa_id in unmatched[:20]:
            if aa_id in nt_sequences:  # Header exists but sequence didn't match
                details = match_details.get(aa_id, {})
                aa_len = len(aa_sequences[aa_id].replace('*', ''))
                nt_len = len(nt_sequences[aa_id])
                expected_min = aa_len * 3
                
                f.write(f"\n{aa_id}:\n")
                f.write(f"  AA length: {aa_len} amino acids\n")
                f.write(f"  NT length: {nt_len} nucleotides\n")
                f.write(f"  Expected min NT: {expected_min} nucleotides\n")
                f.write(f"  Length sufficient: {'Yes' if nt_len >= expected_min else 'No'}\n")
                f.write(f"  AA sequence (first 50): {aa_sequences[aa_id][:50]}\n")
                f.write(f"  NT sequence (first 150): {nt_sequences[aa_id][:150]}\n")
        
        # Overall statistics
        f.write("\n\nOVERALL STATISTICS:\n")
        aa_lengths = [len(seq.replace('*', '')) for seq in aa_sequences.values()]
        nt_lengths = [len(seq) for seq in nt_sequences.values()]
        
        f.write(f"AA sequences - Min: {min(aa_lengths)}, Max: {max(aa_lengths)}, Avg: {sum(aa_lengths)/len(aa_lengths):.1f}\n")
        f.write(f"NT sequences - Min: {min(nt_lengths)}, Max: {max(nt_lengths)}, Avg: {sum(nt_lengths)/len(nt_lengths):.1f}\n")
        
        # Check for common issues
        f.write("\nPOSSIBLE ISSUES TO CHECK:\n")
        short_nt = sum(1 for aa_id in unmatched if aa_id in nt_sequences and len(nt_sequences[aa_id]) < len(aa_sequences[aa_id].replace('*', '')) * 3)
        f.write(f"- Sequences where NT is too short for AA: {short_nt}\n")
        f.write("- Consider if NT sequences contain introns that need splicing\n")
        f.write("- Consider if sequences are on reverse strand\n")
        f.write("- Consider if there are sequencing errors or ambiguous bases\n")


def write_fasta_output(results, fasta_output_file):
    """Write codon sequences to FASTA format."""
    with open(fasta_output_file, 'w') as f:
        for gene_id, data in results.items():
            strand_symbol = '+' if data['strand'] == 1 else '-'
            header = f">{gene_id}_codons | {strand_symbol} | frame_{data['frame']} | aa_pos_{data['aa_start_pos']}"
            f.write(f"{header}\n")
            f.write(f"{data['coding_seq']}\n")

def main():
    parser = argparse.ArgumentParser(description='Extract codons from nucleotide sequences corresponding to amino acid sequences')
    parser.add_argument('-a', '--aa_file', help='FASTA file with amino acid sequences')
    parser.add_argument('-n', '--nt_file', help='FASTA file with nucleotide sequences')
    parser.add_argument('-o', '--output', default='codon_results.txt', help='Output file (default: codon_results.txt)')
    parser.add_argument('-f', '--fasta', default='codon_sequences.fasta', help='FASTA output file with codon sequences (default: codon_sequences.fasta)')
    parser.add_argument('-d', '--diagnostic', default='diagnostic_report.txt', help='Diagnostic report for unmatched sequences (default: diagnostic_report.txt)')
    parser.add_argument('-v', '--verbose', action='store_true', help='Enable verbose output')
    parser.add_argument('-q', '--quiet', action='store_true', help='Suppress all output except errors')
    
    args = parser.parse_args()
    
    # Set verbosity level
    verbose = args.verbose and not args.quiet
    quiet = args.quiet
    
    # Read input files
    if not quiet:
        print(f"Reading amino acid sequences from {args.aa_file}...")
    aa_sequences = read_fasta(args.aa_file)
    
    if not quiet:
        print(f"Reading nucleotide sequences from {args.nt_file}...")
    nt_sequences = read_fasta(args.nt_file)
    
    if not quiet:
        print(f"Found {len(aa_sequences)} amino acid sequences and {len(nt_sequences)} nucleotide sequences.")
    
    # Match sequences and extract codons
    results, unmatched, match_details = match_sequences(aa_sequences, nt_sequences, verbose)
    
    # Write results
    write_results(results, args.output)
    write_fasta_output(results, args.fasta)
    write_diagnostic_report(unmatched, match_details, aa_sequences, nt_sequences, args.diagnostic)
    
    # Print summary
    if not quiet:
        print(f"\nSummary:")
        print(f"Successfully processed: {len(results)} sequences")
        print(f"Unmatched sequences: {len(unmatched)}")
        
        if unmatched:
            print(f"Unmatched amino acid sequences: {len(unmatched)} out of {len(aa_sequences)}")
            print(f"Success rate: {len(results)/len(aa_sequences)*100:.1f}%")
        
        print(f"Results written to: {args.output}")
        print(f"FASTA sequences written to: {args.fasta}")
        print(f"Diagnostic report written to: {args.diagnostic}")
        print(f"\nCheck the diagnostic report for details on why sequences didn't match.")

if __name__ == "__main__":
    # Check if BioPython is available
    try:
        from Bio import SeqIO
        from Bio.Seq import Seq
    except ImportError:
        print("Error: BioPython is required. Install with: pip install biopython")
        sys.exit(1)
    
    main()

'''
#!/usr/bin/env python3
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from Bio import pairwise2

def extract_matching_codons(aa_fasta, nt_fasta, output_fasta):
    # Load nucleotide sequences
    nt_dict = {rec.id: rec.seq for rec in SeqIO.parse(nt_fasta, "fasta")}

    with open(output_fasta, "w") as out:
        for aa_rec in SeqIO.parse(aa_fasta, "fasta"):
            seq_id = aa_rec.id
            if seq_id not in nt_dict:
                print(f"Warning: {seq_id} not found in nucleotide FASTA")
                continue

            aa_seq = str(aa_rec.seq)
            nt_seq = str(nt_dict[seq_id])

            # Translate CDS (frame 0)
            translated_nt = str(Seq(nt_seq).translate(to_stop=False))

            # Align protein sequence to translated CDS
            aln = pairwise2.align.globalms(
                aa_seq, translated_nt,
                2,    # match score
                -1,   # mismatch penalty
                -5,   # gap open penalty
                -1    # gap extend penalty
            )[0]

            prot_aln, trans_aln = aln.seqA, aln.seqB

            codons = []
            nt_pos = 0
            for p_aa, t_aa in zip(prot_aln, trans_aln):
                if t_aa != "-":
                    codon = nt_seq[nt_pos*3:nt_pos*3+3]
                    nt_pos += 1
                else:
                    codon = None

                # Keep codon only if:
                # - The aligned amino acid matches
                # - It's not a stop codon
                if p_aa != "-" and t_aa != "-" and p_aa == t_aa and p_aa != "*":
                    codons.append(codon)

            out.write(f">{seq_id}\n{''.join(codons)}\n")

def main():
    parser = argparse.ArgumentParser(
        description="Extract codons from CDS that exactly match protein sequences, removing internal extra nucleotides and skipping stop codons."
    )
    parser.add_argument("-a", "--aa_fasta", required=True, help="Amino acid FASTA file")
    parser.add_argument("-n", "--nt_fasta", required=True, help="Nucleotide CDS FASTA file")
    parser.add_argument("-o", "--output", required=True, help="Output FASTA file with matching codons only")
    args = parser.parse_args()

    extract_matching_codons(args.aa_fasta, args.nt_fasta, args.output)

if __name__ == "__main__":
    main()
'''