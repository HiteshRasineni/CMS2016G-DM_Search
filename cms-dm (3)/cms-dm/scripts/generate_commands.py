#!/usr/bin/env python3
"""Generate commands for 85 parallel tabs"""

content = 'Commands to run in 85 separate CMD tabs (10 files per tab):\n'
content += '(First run: scripts\\setup_container.bat to copy files into container)\n\n'

for i in range(1, 86):
    content += f'Tab {i}:\n'
    content += f'docker exec 1d1c7348785899ef08d3d1078f6f93d27432beaaf9be6831e66b62963590ca2f bash -lc "CMSDM_PROJECT=/code/cms-dm FILELIST=/code/cms-dm/docs/rootsurl_parts/rootsurl_part_{i:02d}.txt OUTFILE=/code/cms-dm/outputs/DerivedFeatures_part_{i:02d}.root MAXEVENTS=-1 PARALLEL=1 NTHREADS=1 BATCH_SIZE=1 bash /code/cms-dm/scripts/run_streaming_pipeline.sh"\n\n'

with open('scripts/run_parallel_commands_85tabs.txt', 'w') as f:
    f.write(content)

print('File created successfully with 85 commands!')
