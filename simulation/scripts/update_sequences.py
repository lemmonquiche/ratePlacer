#!/usr/bin/env python3
"""
Script to update sequences in BEAST XML files with sequences from FASTA files.
Supports both BEAST1 and BEAST2 XML formats.

Copied from the paper's scripts; the only change is that the template XML may be gzipped.

Usage:
    python update_sequences.py input.xml sequences.fasta.gz [-o output.xml] [--beast-version {1,2}]
    python update_sequences.py input.xml reference.fasta.gz sample.fasta.gz [-o output.xml] [--beast-version {1,2}]

Arguments:
    input.xml: Input XML file to update
    sequences.fasta.gz: One or more FASTA files with sequences (gzipped or plain)
    -o, --output: Optional output file (default: overwrites input)
    --beast-version: Specify BEAST version (1 or 2, default: auto-detect)
"""

import sys
import gzip
import re
import argparse
from typing import Dict, Tuple


def _open_text(path: str):
    """Open a plain or gzipped text file (templates in inputs/beast_templates are gzipped)."""
    with open(path, 'rb') as fh:
        magic = fh.read(2)
    return gzip.open(path, 'rt') if magic == b'\x1f\x8b' else open(path, 'r')


def parse_fasta_gz(fasta_file: str) -> Dict[str, str]:
    """Parse a FASTA file (gzipped or plain) and return a dictionary of sequence_name -> sequence."""
    sequences = {}
    current_name = None
    current_sequence = []
    
    # Try to open as gzipped file first, fallback to regular file
    try:
        with gzip.open(fasta_file, 'rt') as f:
            # Test if it's a valid gzip file by reading a small amount
            f.read(1)
            f.seek(0)
            # Process the file within the context manager
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous sequence if exists
                    if current_name is not None:
                        sequences[current_name] = ''.join(current_sequence)
                    
                    # Start new sequence
                    current_name = line[1:]  # Remove '>' character
                    current_sequence = []
                else:
                    current_sequence.append(line)
            
            # Save last sequence
            if current_name is not None:
                sequences[current_name] = ''.join(current_sequence)
                
    except (gzip.BadGzipFile, UnicodeDecodeError):
        # Not a gzip file, open as regular text file
        with open(fasta_file, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Save previous sequence if exists
                    if current_name is not None:
                        sequences[current_name] = ''.join(current_sequence)
                    
                    # Start new sequence
                    current_name = line[1:]  # Remove '>' character
                    current_sequence = []
                else:
                    current_sequence.append(line)
            
            # Save last sequence
            if current_name is not None:
                sequences[current_name] = ''.join(current_sequence)
    
    return sequences


def detect_beast_version(xml_file: str) -> int:
    """Detect BEAST version from XML file structure."""
    with _open_text(xml_file) as f:
        content = f.read()
    
    # Check for BEAST2 pattern: <sequence ... value="..." />
    if re.search(r'<sequence[^>]*value="[^"]*"[^>]*/?>', content):
        return 2
    # Check for BEAST1 pattern: <sequence><taxon idref="..."/>...sequence_data...</sequence>
    elif re.search(r'<sequence>\s*<taxon idref="[^"]*"/>', content):
        return 1
    else:
        # Default to BEAST2 if uncertain
        return 2


def update_xml_sequences_beast2(xml_file: str, sequences: Dict[str, str]) -> str:
    """Update sequences in BEAST2 XML file and return the modified XML content."""
    
    # Read the XML file
    with _open_text(xml_file) as f:
        content = f.read()
    
    # Use regex to find and replace sequence elements
    # Pattern matches: <sequence id="..." taxon="..." ... value="...sequence..." />
    pattern = r'<sequence\s+([^>]*?)value="[^"]*"([^>]*?)>'
    
    def replace_sequence(match):
        pre_attrs = match.group(1)
        post_attrs = match.group(2)
        
        # Extract taxon name from attributes
        taxon_match = re.search(r'taxon="([^"]*)"', pre_attrs + post_attrs)
        if not taxon_match:
            return match.group(0)  # Return unchanged if no taxon found
        
        taxon_name = taxon_match.group(1)
        
        # Look for matching sequence
        if taxon_name in sequences:
            new_sequence = sequences[taxon_name]
            return f'<sequence {pre_attrs}value="{new_sequence}"{post_attrs}>'
        else:
            # No matching sequence found, return original
            return match.group(0)
    
    # Replace all sequence elements
    updated_content = re.sub(pattern, replace_sequence, content)
    
    return updated_content


def update_xml_sequences_beast1(xml_file: str, sequences: Dict[str, str]) -> str:
    """Update sequences in BEAST1 XML file and return the modified XML content."""
    
    # Read the XML file
    with _open_text(xml_file) as f:
        content = f.read()
    
    # Pattern matches: <sequence><taxon idref="taxon_name"/>sequence_data</sequence>
    pattern = r'<sequence>\s*<taxon idref="([^"]*?)"/>\s*([^<]*?)\s*</sequence>'
    
    def replace_sequence(match):
        taxon_name = match.group(1)
        
        # Look for matching sequence
        if taxon_name in sequences:
            new_sequence = sequences[taxon_name]
            return f'<sequence>\n\t\t\t<taxon idref="{taxon_name}"/>\n\t\t\t{new_sequence}\n\t\t</sequence>'
        else:
            # No matching sequence found, return original
            return match.group(0)
    
    # Replace all sequence elements
    updated_content = re.sub(pattern, replace_sequence, content, flags=re.DOTALL)
    
    return updated_content


def update_sequence_length_in_xml(content: str, new_length: int) -> str:
    """Update the nchar parameter in XML comments to reflect actual sequence length."""
    # Look for nchar parameter in comments and update it
    pattern = r'(<!--[^>]*nchar=)\d+([^>]*-->)'
    
    def replace_nchar(match):
        return f"{match.group(1)}{new_length}{match.group(2)}"
    
    updated_content = re.sub(pattern, replace_nchar, content)
    return updated_content


def update_output_filenames_in_xml(content: str, old_prefix: str, new_prefix: str) -> str:
    """Update output filename prefixes in XML file attributes."""
    # Pattern to match filename attributes with the old prefix
    patterns = [
        # operatorAnalysis="old_prefix.ops"
        (rf'(operatorAnalysis="){re.escape(old_prefix)}(\.ops")', rf'\g<1>{new_prefix}\g<2>'),
        # fileName="old_prefix.log"
        (rf'(fileName="){re.escape(old_prefix)}(\.log")', rf'\g<1>{new_prefix}\g<2>'),
        # fileName="old_prefix.trees" 
        (rf'(fileName="){re.escape(old_prefix)}(\.trees")', rf'\g<1>{new_prefix}\g<2>'),
        # fileName="old_prefix.chkpt"
        (rf'(fileName="){re.escape(old_prefix)}(\.chkpt")', rf'\g<1>{new_prefix}\g<2>'),
    ]
    
    updated_content = content
    for pattern, replacement in patterns:
        updated_content = re.sub(pattern, replacement, updated_content)
    
    return updated_content


def detect_filename_prefix_in_xml(xml_file: str) -> str:
    """Detect the current filename prefix used in the XML file."""
    with _open_text(xml_file) as f:
        content = f.read()
    
    # Look for fileName attributes to detect the current prefix
    filename_match = re.search(r'fileName="([^"]+)\.(?:log|trees|chkpt)"', content)
    if filename_match:
        return filename_match.group(1)
    
    # Fallback: look for operatorAnalysis attribute
    ops_match = re.search(r'operatorAnalysis="([^"]+)\.ops"', content)
    if ops_match:
        return ops_match.group(1)
    
    return None


def update_xml_sequences(xml_file: str, sequences: Dict[str, str], beast_version: int = None, new_filename_prefix: str = None) -> str:
    """Update sequences in XML file and return the modified XML content."""
    
    if beast_version is None:
        beast_version = detect_beast_version(xml_file)
    
    if beast_version == 1:
        updated_content = update_xml_sequences_beast1(xml_file, sequences)
    elif beast_version == 2:
        updated_content = update_xml_sequences_beast2(xml_file, sequences)
    else:
        raise ValueError(f"Unsupported BEAST version: {beast_version}")
    
    # Update sequence length parameter if sequences are available
    if sequences:
        # Get the length of the first sequence (assuming all sequences have the same length)
        first_sequence = next(iter(sequences.values()))
        sequence_length = len(first_sequence)
        updated_content = update_sequence_length_in_xml(updated_content, sequence_length)
    
    # Update filename prefixes if requested
    if new_filename_prefix:
        old_prefix = detect_filename_prefix_in_xml(xml_file)
        if old_prefix:
            updated_content = update_output_filenames_in_xml(updated_content, old_prefix, new_filename_prefix)
    
    return updated_content


def main():
    parser = argparse.ArgumentParser(
        description='Update sequences in BEAST XML file with sequences from FASTA file(s)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    
    parser.add_argument('xml_file', help='Input XML file to update')
    parser.add_argument('fasta_files', nargs='+', help='FASTA file(s) with sequences (gzipped or plain)')
    parser.add_argument('-o', '--output', help='Output XML file (default: overwrite input)')
    parser.add_argument('-p', '--prefix', help='New filename prefix for output files (e.g., logs, trees)')
    parser.add_argument('-q', '--quiet', action='store_true', help='Suppress output messages')
    parser.add_argument('--beast-version', type=int, choices=[1, 2], 
                       help='Specify BEAST version (1 or 2, default: auto-detect)')
    parser.add_argument('--force', action='store_true', 
                       help='Force update even if some sequences are missing from FASTA files')
    
    args = parser.parse_args()
    
    # Set output file
    output_file = args.output if args.output else args.xml_file
    
    try:
        # Load sequences from all FASTA files
        all_sequences = {}
        
        for i, fasta_file in enumerate(args.fasta_files):
            if not args.quiet:
                print(f"Loading sequences from {fasta_file}...")
            sequences = parse_fasta_gz(fasta_file)
            if not args.quiet:
                print(f"Loaded {len(sequences)} sequences")
            
            # Combine sequences (later files override earlier ones if same name)
            all_sequences = {**all_sequences, **sequences}
        
        if not args.quiet:
            if len(args.fasta_files) == 1:
                print(f"Using single FASTA file with {len(all_sequences)} sequences")
            else:
                print(f"Combined {len(args.fasta_files)} FASTA files with {len(all_sequences)} total sequences")
        
        # Detect or use specified BEAST version
        beast_version = args.beast_version
        if beast_version is None:
            beast_version = detect_beast_version(args.xml_file)
        
        if not args.quiet:
            print(f"Detected BEAST version: {beast_version}")
            print(f"Updating sequences in {args.xml_file}...")
            if args.prefix:
                old_prefix = detect_filename_prefix_in_xml(args.xml_file)
                if old_prefix:
                    print(f"Updating output filename prefix from '{old_prefix}' to '{args.prefix}'...")
        updated_xml = update_xml_sequences(args.xml_file, all_sequences, beast_version, args.prefix)
        
        if not args.quiet:
            print(f"Writing updated XML to {output_file}...")
        with open(output_file, 'w') as f:
            f.write(updated_xml)
        
        if not args.quiet:
            print("Sequence update completed successfully!")
        
        # Report which sequences were found/updated
        with _open_text(args.xml_file) as f:
            original_content = f.read()
        
        # Count how many sequences were in the XML
        if beast_version == 1:
            # BEAST1: <taxon idref="taxon_name"/>
            xml_sequences = re.findall(r'<taxon idref="([^"]*?)"/>', original_content)
        else:
            # BEAST2: taxon="taxon_name"
            xml_sequences = re.findall(r'taxon="([^"]*)"', original_content)
        xml_sequence_names = set(xml_sequences)
        
        matched = xml_sequence_names.intersection(set(all_sequences.keys()))
        unmatched = xml_sequence_names - set(all_sequences.keys())
        
        if not args.quiet:
            print(f"\nSummary:")
            print(f"- XML sequences found: {len(xml_sequence_names)}")
            print(f"- Sequences matched and updated: {len(matched)}")
            print(f"- Sequences not found in FASTA files: {len(unmatched)}")
            
            if unmatched:
                print(f"Unmatched sequences: {', '.join(sorted(list(unmatched))[:10])}{'...' if len(unmatched) > 10 else ''}")
        
        # Check if all sequences were updated
        if len(unmatched) > 0:
            print(f"\nWARNING: {len(unmatched)} sequences in the XML file were NOT updated!", file=sys.stderr)
            print(f"This could cause downstream analysis issues.", file=sys.stderr)
            print(f"Missing sequences: {', '.join(sorted(list(unmatched)))}", file=sys.stderr)
            
            if not args.force:
                # Ask user if they want to continue
                if not args.quiet:
                    response = input("\nDo you want to continue anyway? (y/N): ")
                    if response.lower() not in ['y', 'yes']:
                        print("Operation cancelled. Please ensure all sequences are available in the FASTA files.", file=sys.stderr)
                        return 1
                else:
                    # In quiet mode, fail by default for safety
                    print("Operation cancelled due to missing sequences. Use --force to override.", file=sys.stderr)
                    return 1
            else:
                print("Continuing due to --force flag, but be aware of potential issues.", file=sys.stderr)
        else:
            if not args.quiet:
                print(f"\n✓ SUCCESS: All {len(xml_sequence_names)} sequences in the XML file were successfully updated!")
    
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1
    
    return 0


if __name__ == '__main__':
    sys.exit(main())