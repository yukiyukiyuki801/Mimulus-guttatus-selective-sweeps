"""Wait for the scheduler's hourly submit quota, then restore Slurm monitoring.
Runs under the current three-day compute allocation; no model polling tokens.
"""
from pathlib import Path
import sys,time,os,fcntl
sys.path.insert(0,str(Path(__file__).resolve().parent))
import resource_helpers as H
with (H.ROOT/'design/resume_monitor.lock').open('a') as lock:
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    while not H.stopped():
        try:
            H.verify()
            job=H.launch_monitor()
            H.write(H.ROOT/'results/resume_monitor.json',dict(state='scheduled',job=job,time=time.time()))
            break
        except H.SubmissionDeferred as e:
            H.write(H.ROOT/'results/resume_monitor.json',dict(state='waiting_for_scheduler_submit_quota',error=str(e)[-1000:],time=time.time(),pid=os.getpid()))
        except Exception as e:
            H.write(H.ROOT/'results/resume_monitor.json',dict(state='retrying_monitor_submission',error=repr(e),time=time.time(),pid=os.getpid()))
        time.sleep(60)
