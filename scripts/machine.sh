#!/usr/bin/env bash
# Print the hardware and software this machine has, and the state it is in.
#
#   bash scripts/machine.sh           print the specification and the current state
#   bash scripts/machine.sh --check   the same, then exit non-zero if the machine is
#                                     not quiet enough for timing (bench.sh runs this)
#
# The printed block is the one to quote for any measurement.
set -u
CHECK=0; [ "${1:-}" = "--check" ] && CHECK=1

CPU=$(lscpu | awk -F: '/Model name/{sub(/^ +/,"",$2); print $2}')
LOG=$(lscpu | awk -F: '/^CPU\(s\):/{sub(/^ +/,"",$2); print $2}')
TPC=$(lscpu | awk -F: '/Thread\(s\) per core/{sub(/^ +/,"",$2); print $2}')
CORES_PHYS=$(lscpu | awk -F: '/Core\(s\) per socket/{sub(/^ +/,"",$2); print $2}')
L2=$(lscpu | awk -F: '/^L2 cache/{sub(/^ +/,"",$2); print $2}')
L3=$(lscpu | awk -F: '/^L3 cache/{sub(/^ +/,"",$2); print $2}')
MEM=$(awk '/MemTotal/{printf "%.1f GiB", $2/1048576}' /proc/meminfo)
AVAIL=$(awk '/MemAvailable/{printf "%.1f", $2/1048576}' /proc/meminfo)
OS=$(. /etc/os-release && echo "$PRETTY_NAME")
KERNEL=$(uname -r)
GCC=$(gcc -dumpfullversion 2>/dev/null || echo "not installed")
MPI=$(ompi_info --version 2>/dev/null | head -1 | sed 's/^ *//' || true); MPI=${MPI:-not installed}
GOV=$(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo unknown)
LOAD=$(awk '{print $1}' /proc/loadavg)

echo "CPU          $CPU"
echo "cores        $CORES_PHYS physical, $TPC threads per core, $LOG logical CPUs"
echo "cache        L2 $L2, L3 $L3"
echo "memory       $MEM total, $AVAIL GiB available now"
echo "OS           $OS, kernel $KERNEL"
echo "gcc          $GCC"
echo "MPI          $MPI"
echo "governor     $GOV"
echo "load (1 min) $LOAD on $LOG logical CPUs"

[ "$CHECK" = 1 ] || exit 0

echo
bad=0
if awk -v l="$LOAD" -v c="$LOG" 'BEGIN{exit !(l > c*0.25)}'; then
    echo "NOT QUIET: load is above 25% of the CPUs"; bad=1; fi
if awk -v f="$AVAIL" 'BEGIN{exit !(f < 3.0)}'; then
    echo "NOT QUIET: less than 3 GiB of memory available, large grids would swap"; bad=1; fi
if [ "$GOV" = powersave ]; then
    echo "WARNING: governor is powersave, so clock speed can change during a run"; fi
if [ $bad -ne 0 ]; then
    echo "Close other applications and wait for the load to settle, then run again."
    exit 1
fi
echo "quiet enough to measure"
