#!/usr/bin/env python3
"""Tell Snakemake whether a Slurm job is running, succeeded or failed (via sacct).

Without this, a job that Slurm kills (time limit, out of memory, node failure) never reports
back and Snakemake waits forever. When sacct fails, the reason is written to stderr and the
job is reported as running.
usage (called by Snakemake): status.py <slurm_job_id>
"""
import subprocess
import sys
import time

jobid = sys.argv[1].split(";")[0]
state = ""
problem = ""
for attempt in range(5):
    if attempt:
        time.sleep(5)
    try:
        run = subprocess.run(["sacct", "-j", jobid, "-X", "-n", "-P", "-o", "State"],
                             capture_output=True, text=True, timeout=60)
    except Exception as e:  # sacct is not installed, or it did not answer within 60 s
        problem = str(e)
        continue
    out = run.stdout.strip()
    if out:
        state = out.splitlines()[0].split()[0]
        break
    problem = " ".join(run.stderr.split())  # empty for a job that sacct does not list yet
if not state and problem:
    print(f"status.py: sacct gave no state for job {jobid} ({problem}). "
          "The job is reported as running.", file=sys.stderr)

if state == "COMPLETED":
    print("success")
elif state in ("", "PENDING", "RUNNING", "REQUEUED", "RESIZING", "SUSPENDED", "COMPLETING", "CONFIGURING"):
    print("running")  # empty = sacct does not list the job yet, or sacct failed
else:  # FAILED, TIMEOUT, OUT_OF_MEMORY, CANCELLED, NODE_FAIL, PREEMPTED, BOOT_FAIL, DEADLINE
    print("failed")
