#!/usr/bin/env python3
"""Stop a read of a remote alignment file that has stopped moving, so that the step that started it asks again.

  stalled_remote_reads.py LOG --root PID [--after-a-wake 5] [--otherwise 45] [--every 60] [--hours 24]

Added on 2026-12-21, during part 1 of the pilot, after the machine had run out of battery and slept
for four minutes (20:24 to 20:28 CST): one `samtools view` on HPRC's alignment file never moved
again after the wake, with its connections still open, and the step that waited for it would have
waited for good. Every step of the pilot that reads a remote alignment asks again when a request
fails (`adjudicate.fetch`: four tries; `copyproof.joins.audit_points` marks the place and
`complete_fetches.py` asks it again), but none of them gives up on a request that neither fails nor
moves. The downloads do: curl is told to.

What it does. Once a minute it lists the `samtools view` processes that read from an http(s)
address and descend from the process ROOT (the session that runs the pilot, so that no other
session's work is touched), with the CPU time of each. A read is stopped (the terminate signal, and
a line in LOG) when its CPU time has not changed

  for AFTER_A_WAKE minutes since the machine woke, if the read was running when it went to sleep;
  for OTHERWISE minutes, in any other case.

The second bound is long on purpose. The data drive stops taking writes for ten to twenty minutes
now and then and goes on by itself, and a read whose output goes to the drive stands still with it:
such a read is to be waited for, not stopped. A sleep is told from the clock: a look that comes much
later than a minute after the one before it.

It makes no call, reads no result and changes none: a request that it stops is one that the step
then makes again, as after any failed request. It ends after HOURS, or when a file named STOP_WATCH
appears beside LOG.
"""

from __future__ import annotations

import argparse
import os
import re
import signal
import subprocess
import time
from pathlib import Path

REMOTE = re.compile(r"\bsamtools view\b.*https?://")
WRAPPERS = ("bash ", "sh ", "zsh ", "/bin/")  # a shell that holds such a command line is not the read itself
SLEPT = 90  # a look this many seconds later than due: the machine slept in between


def processes() -> dict[int, tuple[int, str, str]]:
    """Every process: its parent, its CPU time as ps prints it, and its command line."""
    out = {}
    for line in subprocess.run(["ps", "-axo", "pid=,ppid=,time=,command="], capture_output=True, text=True).stdout.splitlines():
        parts = line.split(None, 3)
        if len(parts) == 4 and parts[0].isdigit():
            out[int(parts[0])] = (int(parts[1]), parts[2], parts[3])
    return out


def descends(pid: int, root: int, ps: dict[int, tuple[int, str, str]]) -> bool:
    seen = set()
    while pid in ps and pid not in seen:
        if pid == root:
            return True
        seen.add(pid)
        pid = ps[pid][0]
    return False


def look(before: dict[int, dict], ps: dict[int, tuple[int, str, str]], root: int, now: float, woke: bool, after_a_wake: float,
         otherwise: float) -> tuple[dict[int, dict], list[int]]:
    """The remote reads under `root`: for each the CPU time last seen, since when it has not changed, and whether it was
    running when the machine went to sleep. And those to stop: unchanged for `after_a_wake` seconds since a wake they slept
    through, or for `otherwise` seconds. `woke` says that the machine slept between the look before and this one."""
    seen, stop = {}, []
    for pid, (_, cpu, command) in ps.items():
        if not REMOTE.search(command) or command.startswith(WRAPPERS) or not descends(pid, root, ps):
            continue
        was = before.get(pid)
        if was is None or was["cpu"] != cpu:
            seen[pid] = {"cpu": cpu, "since": now, "slept": False}
        elif woke:  # it was running when the machine went to sleep: its time starts again at the wake, with the short bound
            seen[pid] = {"cpu": cpu, "since": now, "slept": True}
        else:
            seen[pid] = was
        if now - seen[pid]["since"] >= (after_a_wake if seen[pid]["slept"] else otherwise):
            stop.append(pid)
    return seen, stop


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("log")
    ap.add_argument("--root", type=int, required=True, help="only reads that descend from this process are looked at")
    ap.add_argument("--after-a-wake", type=float, default=5, help="minutes without a change of CPU time, for a read that was running when the machine slept")
    ap.add_argument("--otherwise", type=float, default=45, help="minutes without a change of CPU time, for any other read")
    ap.add_argument("--every", type=float, default=60, help="seconds between looks")
    ap.add_argument("--hours", type=float, default=24)
    a = ap.parse_args()
    log = Path(a.log)
    if not descends(os.getpid(), a.root, processes()):
        print(f"this process does not descend from {a.root}: not watching")
        return 2

    def say(text: str) -> None:
        print(text, flush=True)
        with log.open("a") as f:
            f.write(text + "\n")

    say(f"[{time.strftime('%F %T')}] watching the remote reads under process {a.root}: stopped when they do not move for {a.after_a_wake:g} minutes "
        f"after a sleep, or for {a.otherwise:g} minutes otherwise")
    before: dict[int, dict] = {}
    end, last = time.time() + a.hours * 3600, time.time()
    while time.time() < end and not (log.parent / "STOP_WATCH").exists():
        now = time.time()
        woke = now - last > a.every + SLEPT
        if woke:
            say(f"[{time.strftime('%F %T')}] the machine slept for about {(now - last - a.every) / 60:.0f} minutes; {len(before)} remote reads were running")
        last = now
        ps = processes()
        before, stop = look(before, ps, a.root, now, woke, a.after_a_wake * 60, a.otherwise * 60)
        for pid in stop:
            command = re.sub(r"https?://\S+/", ".../", ps[pid][2])[:160]
            try:
                os.kill(pid, signal.SIGTERM)
                say(f"[{time.strftime('%F %T')}] stopped {pid}: CPU time {ps[pid][1]} unchanged for {(now - before[pid]['since']) / 60:.0f} minutes"
                    f"{' since the wake' if before[pid]['slept'] else ''}: {command}")
            except ProcessLookupError:
                pass
            before.pop(pid, None)
        time.sleep(a.every)
    say(f"[{time.strftime('%F %T')}] the watch ends")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
