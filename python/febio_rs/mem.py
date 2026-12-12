"""Memory of runs (ROADMAP 6.8): peak resident memory of a febio4 child process, the
process's own peak, and the memory available for more runs. Sizes in MB (2**20 bytes)."""
import os
import subprocess
import sys
import threading

MB = 1024.0 * 1024.0


def _maxrss_mb(ru):
    # ru_maxrss: kilobytes on Linux, bytes on macOS
    return ru.ru_maxrss / (MB if sys.platform == "darwin" else 1024.0)


def process_peak_mb():
    """Peak resident memory of this process so far (None where unknown)."""
    try:
        import resource
        return _maxrss_mb(resource.getrusage(resource.RUSAGE_SELF))
    except (ImportError, OSError):
        return None


def current_rss_mb():
    """Resident memory of this process now (Linux; None elsewhere)."""
    try:
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / MB
    except (OSError, ValueError, IndexError):
        return None


def available_mb():
    """Memory available to new processes without swapping (Linux MemAvailable; free
    physical pages elsewhere; None if unknown)."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:
        pass
    try:
        return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / MB
    except (ValueError, OSError, AttributeError):
        return None


def run_measured(args, cwd, env, timeout):
    """subprocess.run(args, capture_output=True, text=True) that also returns the child's
    peak resident memory (MB, None where wait4 is missing): (CompletedProcess, peak)."""
    if not hasattr(os, "wait4"):
        return subprocess.run(args, cwd=cwd, env=env, capture_output=True, text=True,
                              timeout=timeout), None
    p = subprocess.Popen(args, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True)
    out = {}

    def read(name, stream):
        out[name] = stream.read()

    readers = [threading.Thread(target=read, args=(k, s)) for k, s in (("o", p.stdout), ("e", p.stderr))]
    for t in readers:
        t.start()
    timer, fired = None, []
    if timeout is not None:
        def kill():
            fired.append(True)
            p.kill()
        timer = threading.Timer(timeout, kill)
        timer.start()
    _, status, ru = os.wait4(p.pid, 0)
    if timer:
        timer.cancel()
    for t in readers:
        t.join()
    p.stdout.close()
    p.stderr.close()
    p.returncode = os.waitstatus_to_exitcode(status)
    if fired:
        raise subprocess.TimeoutExpired(args, timeout, out.get("o", ""), out.get("e", ""))
    cp = subprocess.CompletedProcess(args, p.returncode, out.get("o", ""), out.get("e", ""))
    return cp, _maxrss_mb(ru)
