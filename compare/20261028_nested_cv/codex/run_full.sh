#!/bin/zsh
# Launch this wrapper with nohup; it records the terminal exit status.
cd -- "${0:A:h}" || exit 1
export PYTHONDONTWRITEBYTECODE=1
"${PYTHON:-python3}" -u analysis.py --mode full
run_exit=$?
if [ "$run_exit" -eq 0 ]; then
  "${PYTHON:-python3}" finalize_notes.py
  run_exit=$?
fi
printf '%s\n' "$run_exit" > full_run.exit
exit "$run_exit"
