"""Resource limits for the opt-in E01 test. Use an isolated pytest process."""
from __future__ import annotations

import os
import sys
from collections import Counter
from contextlib import contextmanager
from time import perf_counter, process_time

MEMORY = 1 << 30
MAX_LOCAL = 2_000_000
MAX_STATES = 100_000
MAX_TRANSITIONS = 100_000_000
SECONDS = 600


class StopPilot(RuntimeError):
    pass


def _windows():
    import ctypes as ct
    from ctypes import wintypes as wt

    class Basic(ct.Structure):
        _fields_ = [
            ("user", ct.c_int64), ("job", ct.c_int64), ("flags", wt.DWORD),
            ("minws", ct.c_size_t), ("maxws", ct.c_size_t), ("processes", wt.DWORD),
            ("affinity", ct.c_size_t), ("priority", wt.DWORD), ("scheduling", wt.DWORD),
        ]

    class Limits(ct.Structure):
        _fields_ = [
            ("basic", Basic), ("io", ct.c_uint64 * 6), ("memory", ct.c_size_t),
            ("job_memory", ct.c_size_t), ("peak", ct.c_size_t), ("job_peak", ct.c_size_t),
        ]

    api = ct.WinDLL("kernel32", use_last_error=True)
    api.CreateJobObjectW.restype = wt.HANDLE
    api.GetCurrentProcess.restype = wt.HANDLE
    process = wt.HANDLE(api.GetCurrentProcess())
    job = wt.HANDLE(api.CreateJobObjectW(None, None))
    allowed, system = ct.c_size_t(), ct.c_size_t()
    if not job or not api.GetProcessAffinityMask(process, ct.byref(allowed), ct.byref(system)):
        raise ct.WinError(ct.get_last_error())
    limits = Limits()
    limits.basic.flags = 0x100 | 0x10  # PROCESS_MEMORY and AFFINITY
    limits.basic.affinity = allowed.value & -allowed.value
    limits.memory = MEMORY
    if not api.SetInformationJobObject(job, 9, ct.byref(limits), ct.sizeof(limits)):
        raise ct.WinError(ct.get_last_error())
    if not api.AssignProcessToJobObject(job, process):
        raise ct.WinError(ct.get_last_error())
    if not api.GetProcessAffinityMask(process, ct.byref(allowed), ct.byref(system)):
        raise ct.WinError(ct.get_last_error())
    if allowed.value != limits.basic.affinity:
        raise StopPilot("CPU affinity")

    def peak():
        if not api.QueryInformationJobObject(job, 9, ct.byref(limits), ct.sizeof(limits), None):
            raise ct.WinError(ct.get_last_error())
        return limits.peak

    return [allowed.value.bit_length()-1], peak


def _linux():
    import resource
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    limit = min(v for v in (soft, hard, MEMORY) if v >= 0)
    resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
    return [cpu], lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024


class Budget:
    def __init__(self):
        self.wall, self.cpu = perf_counter(), process_time()
        self.by_source = Counter()
        self.local = self.states = self.transitions = self.layers = 0
        self.classes = self.groups = 0
        self.wall_by_task, self.cpu_by_task = Counter(), Counter()
        self.cores, self.peak = [], lambda: 0

    def restrict_process(self):
        if sys.platform == "win32":
            self.cores, self.peak = _windows()
        elif sys.platform == "linux":
            self.cores, self.peak = _linux()
        else:
            raise StopPilot("No enforceable process limits on this system")
        self.check()

    def check(self):
        if perf_counter() - self.wall >= SECONDS:
            raise StopPilot("wall time")
        if self.peak() >= MEMORY:
            raise StopPilot("memory")
        if self.local >= MAX_LOCAL:
            raise StopPilot("local evaluations")
        if self.states >= MAX_STATES:
            raise StopPilot("active states")
        if self.transitions >= MAX_TRANSITIONS:
            raise StopPilot("DP transitions")

    @contextmanager
    def measure(self, name):
        """Non-overlapping timers for independent subroutines inside the grid."""
        wall, cpu = perf_counter(), process_time()
        try:
            yield
        finally:
            self.wall_by_task[name] += perf_counter() - wall
            self.cpu_by_task[name] += process_time() - cpu

    def transition(self):
        if self.transitions >= MAX_TRANSITIONS:
            raise StopPilot("DP transitions")
        self.transitions += 1

    def charge(self, source):
        if self.local >= MAX_LOCAL or perf_counter() - self.wall >= SECONDS:
            raise StopPilot("local evaluations or wall time")
        self.local += 1
        self.by_source[source] += 1

    def active(self, count):
        self.states = max(count, self.states)
        if count >= MAX_STATES:
            raise StopPilot("active states")

    def snapshot(self):
        return dict(wall=perf_counter()-self.wall, cpu=process_time()-self.cpu,
                    cores=self.cores, peak_bytes=self.peak(), local=self.local,
                    by_source=dict(self.by_source), peak_states=self.states,
                    transitions=self.transitions, layers=self.layers,
                    wall_by_task=dict(self.wall_by_task), cpu_by_task=dict(self.cpu_by_task),
                    classes=self.classes, groups=self.groups)
