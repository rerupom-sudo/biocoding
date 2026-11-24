#!/bin/zsh
# zsh's automatic background niceness is disallowed by this sandbox.
unsetopt bgnice
cd -- "${0:A:h}" || exit 1
nohup ./run_full.sh > full_run.log 2>&1 < /dev/null &
run_pid=$!
printf '%s\n' "$run_pid" > full_run.pid
printf 'Started background run, PID %s; log: full_run.log\n' "$run_pid"
# Keep the tool's owning session alive: this execution environment can clean
# detached descendants when their launching shell has already exited.
wait "$run_pid"
