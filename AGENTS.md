# Working on si_normalmap

Start design, implementation and review with the caller's result. Is it
a packed map, an unrounded float map or several strengths from one image?
Trace a real input through preparation, allocation, processing and cleanup.
Before adding a dependency, cache or faster kernel, ask what work can
disappear. Name the owner and lifetime of anything retained.

Keep [si_normalmap.h](si_normalmap.h) usable on its own in C and C++.
Preserve the scalar path, public defaults, buffer rules, allocation hooks
and failure behavior. Check who enforces each shortcut's assumptions.
Exercise an input that breaks them and keep valid exceptions working.
Keep advice and reviews read-only.

Use [the worked example and checks](PERFORMANCE.md) when choosing an
implementation or evaluating a speed claim. Cover changed behavior in
[the public API tests](tests/test.c). Compare equivalent results and
whole-call costs. Distinguish predictions and work counts from timings.
Report what you verified and any untested paths.
