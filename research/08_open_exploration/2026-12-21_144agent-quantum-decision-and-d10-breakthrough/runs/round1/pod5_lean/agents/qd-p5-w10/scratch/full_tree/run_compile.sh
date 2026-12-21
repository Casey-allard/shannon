#!/bin/bash
cd "$(dirname "$0")"
start=$(/opt/homebrew/opt/python@3.15/bin/python3 -B -W error -c 'import time; print(time.time())')
/opt/homebrew/bin/lean d8_full_tree.lean > compile.log 2>&1
code=$?
end=$(/opt/homebrew/opt/python@3.15/bin/python3 -B -W error -c 'import time; print(time.time())')
echo $code > exit_code.txt
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error -c "print('wall_seconds', float('$end')-float('$start'))" > compile.time
echo done > DONE
