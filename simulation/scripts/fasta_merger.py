#!/usr/bin/env python3
"""Build a BEAST alignment with one tip per sample ("separate samples" runs, Fig. S1C).

Each read is placed at the start position in its name (<sample>_<start>_<index>); reads of
the same sample are layered into one sequence (a later read overwrites an earlier one where
they overlap), and columns no sample covers are removed. The references are written as given.

Copied unchanged from the paper's scripts.
"""

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path


def open_sequence_file(filepath):
    """Open sequence file (FASTA/FASTQ), handling both gzipped and regular files."""
    filepath = Path(filepath)
    if filepath.suffix.lower() == '.gz':
        return gzip.open(filepath, 'rt')
    else:
        return open(filepath, 'r')


def detect_file_format(filepath):
    """Detect whether file is FASTA or FASTQ format."""
    with open_sequence_file(filepath) as file:
        for line in file:
            line = line.strip()
            if line:
                if line.startswith('>'):
                    return 'fasta'
                elif line.startswith('@'):
                    return 'fastq'
                break
    return 'fasta'  # Default to FASTA if unclear


def parse_sequences(filepath):
    """Parse FASTA or FASTQ file and return dictionary of header: sequence."""
    file_format = detect_file_format(filepath)
    
    if file_format == 'fastq':
        return parse_fastq(filepath)
    else:
        return parse_fasta(filepath)


def parse_fasta(filepath):
    """Parse FASTA file and return dictionary of header: sequence."""
    sequences = {}
    current_header = None
    current_seq = []
    
    with open_sequence_file(filepath) as file:
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                if current_header is not None:
                    sequences[current_header] = ''.join(current_seq)
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        
        if current_header is not None:
            sequences[current_header] = ''.join(current_seq)
    
    return sequences


def parse_fastq(filepath):
    """Parse FASTQ file and return dictionary of header: sequence."""
    sequences = {}
    
    with open_sequence_file(filepath) as file:
        while True:
            # Read header line (starts with @)
            header_line = file.readline()
            if not header_line:
                break
            header_line = header_line.strip()
            if not header_line.startswith('@'):
                continue
            
            # Read sequence line
            seq_line = file.readline()
            if not seq_line:
                break
            seq_line = seq_line.strip()
            
            # Read separator line (starts with +)
            sep_line = file.readline()
            if not sep_line:
                break
            
            # Read quality line
            qual_line = file.readline()
            if not qual_line:
                break
            
            # Store sequence with header (without @ prefix)
            header = header_line[1:]
            sequences[header] = seq_line
    
    return sequences


def parse_sample_header(header):
    """Parse sample header to extract sample name and position information.
    Expected format: Sample_X_POSITION_Y where:
    - Sample_X is the sample name/id
    - POSITION is the start position within reference
    - Y can be ignored (final number)
    """
    parts = header.split('_')
    
    if len(parts) >= 4:
        # Format: Sample_X_POSITION_Y
        try:
            sample_name = '_'.join(parts[:-2])  # Everything except last 2 parts
            position = int(parts[-2])  # Second to last part is the position
            return sample_name, position
        except (ValueError, IndexError):
            pass
    
    if len(parts) >= 3:
        # Try alternative format: Sample_X_POSITION
        try:
            sample_name = '_'.join(parts[:-1])  # Everything except last part
            position = int(parts[-1])  # Last part is position
            return sample_name, position
        except (ValueError, IndexError):
            pass
    
    # If no clear pattern, use whole header as sample name with position 0
    return header, 0


def create_sample_alignments(sample_sequences, reference_length):
    """Create properly positioned alignments for each sample using positional information."""
    sample_alignments = defaultdict(lambda: ['-'] * reference_length)
    
    for header, sequence in sample_sequences.items():
        sample_name, start_position = parse_sample_header(header)
        
        # Place the sequence at the correct position in the alignment
        seq_length = len(sequence)
        for i, char in enumerate(sequence):
            pos = start_position + i
            if pos < reference_length:
                sample_alignments[sample_name][pos] = char
    
    # Convert lists back to strings
    final_alignments = {}
    for sample_name, alignment_list in sample_alignments.items():
        final_alignments[sample_name] = ''.join(alignment_list)
    
    return final_alignments


def align_to_references(sample_sequences, references):
    """Create aligned data with references and properly positioned samples."""
    aligned_data = {}
    
    # Add references to output
    for ref_name, ref_seq in references.items():
        aligned_data[f"REF_{ref_name}"] = ref_seq
    
    # Get reference length (assume all references are same length)
    reference_length = max(len(seq) for seq in references.values()) if references else 0
    
    # Create sample alignments using positional information
    sample_alignments = create_sample_alignments(sample_sequences, reference_length)
    
    # Add samples to output
    for sample_name, sample_seq in sample_alignments.items():
        aligned_data[f"SAMPLE_{sample_name}"] = sample_seq
    
    return aligned_data


def find_max_length(sequences):
    """Find the maximum sequence length."""
    return max(len(seq) for seq in sequences.values()) if sequences else 0


def pad_sequences(sequences, target_length):
    """Pad sequences to target length with gaps (-)."""
    padded = {}
    for header, seq in sequences.items():
        if len(seq) < target_length:
            padded[header] = seq + '-' * (target_length - len(seq))
        else:
            padded[header] = seq
    return padded


def trim_blank_sites(sequences):
    """Remove sites where all SAMPLE sequences have gaps (-). 
    References are preserved but trimmed to match."""
    if not sequences:
        return sequences
    
    # Separate sample sequences from reference sequences
    sample_sequences = {k: v for k, v in sequences.items() if k.startswith('SAMPLE_')}
    reference_sequences = {k: v for k, v in sequences.items() if k.startswith('REF_')}
    
    if not sample_sequences:
        return sequences
    
    # Get sample sequence values as lists
    sample_seq_lists = [list(seq) for seq in sample_sequences.values()]
    seq_length = len(sample_seq_lists[0]) if sample_seq_lists else 0
    
    # Find positions to keep (where at least one sample has non-gap character)
    positions_to_keep = []
    for i in range(seq_length):
        sample_column = [seq_list[i] for seq_list in sample_seq_lists]
        # Keep position if any sample has a non-gap character
        if any(char != '-' for char in sample_column):
            positions_to_keep.append(i)
    
    # Create trimmed sequences
    trimmed = {}
    
    # Trim sample sequences
    sample_headers = list(sample_sequences.keys())
    for j, header in enumerate(sample_headers):
        trimmed_seq = ''.join(sample_seq_lists[j][i] for i in positions_to_keep)
        trimmed[header] = trimmed_seq
    
    # Trim reference sequences to match
    for ref_header, ref_seq in reference_sequences.items():
        ref_seq_list = list(ref_seq)
        trimmed_seq = ''.join(ref_seq_list[i] for i in positions_to_keep if i < len(ref_seq_list))
        trimmed[ref_header] = trimmed_seq
    
    return trimmed


def write_fasta(sequences, output_file):
    """Write sequences to FASTA file in single line format."""
    with open(output_file, 'w') as file:
        for header, sequence in sequences.items():
            # Strip REF_ and SAMPLE_ prefixes from output headers
            clean_header = header
            if header.startswith('REF_'):
                clean_header = header[4:]
            elif header.startswith('SAMPLE_'):
                clean_header = header[7:]
            file.write(f">{clean_header}\n{sequence}\n")


def main():
    parser = argparse.ArgumentParser(
        description='Merge FASTA/FASTQ sequences by sample name and align to references'
    )
    parser.add_argument(
        'sample_file',
        help='Input sample FASTA or FASTQ file (MSA with position info in headers)'
    )
    parser.add_argument(
        'reference_file',
        help='Input reference FASTA or FASTQ file (longer sequences)'
    )
    parser.add_argument(
        'output_file',
        help='Output FASTA file name'
    )
    parser.add_argument(
        '--no-trim',
        action='store_true',
        help='Skip trimming of sites where all samples are blank'
    )
    
    args = parser.parse_args()
    
    print(f"Reading sample file: {args.sample_file}")
    sample_sequences = parse_sequences(args.sample_file)
    print(f"Found {len(sample_sequences)} sample sequences")
    
    print(f"Reading reference file: {args.reference_file}")
    reference_sequences = parse_sequences(args.reference_file)
    print(f"Found {len(reference_sequences)} reference sequences")
    
    print("Aligning samples to references using positional information...")
    aligned_data = align_to_references(sample_sequences, reference_sequences)
    
    # Pad sequences to same length
    max_length = find_max_length(aligned_data)
    print(f"Maximum sequence length: {max_length}")
    aligned_data = pad_sequences(aligned_data, max_length)
    
    if not args.no_trim:
        print("Trimming sites where all samples are blank...")
        original_length = max_length
        aligned_data = trim_blank_sites(aligned_data)
        new_length = len(next(iter(aligned_data.values()))) if aligned_data else 0
        print(f"Trimmed from {original_length} to {new_length} sites")
    
    print(f"Writing output to: {args.output_file}")
    write_fasta(aligned_data, args.output_file)
    
    print("Done!")


if __name__ == "__main__":
    main()