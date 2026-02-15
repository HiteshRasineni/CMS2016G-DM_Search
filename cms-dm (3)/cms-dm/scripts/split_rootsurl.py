#!/usr/bin/env python3
"""Split rootsurl file into parts for parallel processing (approximately 10 files per part)"""

import os

# Read the original file
with open('docs/rootsurl', 'r') as f:
    lines = f.readlines()

total_lines = len(lines)
files_per_part = 10
num_parts = (total_lines + files_per_part - 1) // files_per_part

print(f"Total lines: {total_lines}")
print(f"Files per part: {files_per_part}")
print(f"Creating {num_parts} parts...")

# Create output directory if it doesn't exist
os.makedirs('docs/rootsurl_parts', exist_ok=True)

# Split into parts
for i in range(num_parts):
    start_idx = i * files_per_part
    end_idx = min((i + 1) * files_per_part, total_lines)
    
    part_lines = lines[start_idx:end_idx]
    
    output_file = f'docs/rootsurl_parts/rootsurl_part_{i+1:02d}.txt'
    with open(output_file, 'w') as f:
        f.writelines(part_lines)
    
    print(f"Part {i+1:02d}: {len(part_lines)} lines -> {output_file}")

print(f"\nDone! Created {num_parts} files in docs/rootsurl_parts/")
