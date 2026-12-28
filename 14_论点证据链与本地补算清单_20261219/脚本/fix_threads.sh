#!/bin/bash
# Are the OpenMP threads of a running kappa_driver.py really spread over its cores?  Run on the compute node.
# Measures the cores in use for 20 s; if it is < 4 although > 8 threads exist, resets the CPU affinity of this one
# process to everything its job may use (taskset; the kernel limits it to the job's cpuset), and measures again.
# Does not stop, restart or change the calculation.   bash fix_threads.sh [pattern] [min threads]
pat=${1:-python kappa_driver.py}; minthr=${2:-8}
P=$(pgrep -u "$(id -u)" -f "^[^ ]*$pat" | head -1)
[ -n "$P" ] || { echo "no process matching: $pat"; exit 1; }
used() { local a b h; h=$(getconf CLK_TCK); a=$(sed 's/.*) //' /proc/$P/stat | awk '{print $12+$13}'); sleep "${T:-20}"
  b=$(sed 's/.*) //' /proc/$P/stat | awk '{print $12+$13}'); awk "BEGIN{printf \"%.1f\", ($b-$a)/$h/${T:-20}}"; }
show() { echo "$1: cores used $(used) | threads $(ls /proc/$P/task | wc -l) | distinct cores $(ps -L -o psr= -p $P | sort -u | wc -l) | main thread may use $(awk '/Cpus_allowed_list/{print $2}' /proc/$P/status)"; }
echo "host $(hostname) pid $P"
r=$(show before); echo "$r"; u=$(sed 's/.*cores used \([0-9.]*\).*/\1/' <<< "$r"); n=$(ls /proc/$P/task | wc -l)
if awk "BEGIN{exit !($u < 4 && $n > $minthr)}"; then
  taskset -a -c -p 0-255 $P > /dev/null && echo "affinity reset"; show after
else echo "no change made"; fi
