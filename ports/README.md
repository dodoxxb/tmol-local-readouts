# Optional backends

The fixed-input replay in the main README uses standard Python. Use these paths when working on a backend port.

**Jittor.** Install the local project using `python -m pip install ./ports/jittor` in a Jittor environment. The tested version was Jittor 1.3.11.0 on Python 3.10 (CPU and RTX 5090). With the companion data extracted as described in the [reproduction guide](../docs/REPRODUCTION.md), the following compares the values and weighted coordinate derivative with the saved reference.

```python
import numpy as np
from jittor_endpoints import JittorEndpoints

with np.load("data/endpoint-replay/1MBN-HEM.npz", allow_pickle=False) as case:
    plan = JittorEndpoints(case)
    values, gradient = plan.host_read(case["xyz"], case["weights"])
    np.testing.assert_allclose(values, case["reference"], atol=3e-5, rtol=3e-5)
    np.testing.assert_allclose(gradient, case["reference_gradient"], atol=3e-4, rtol=3e-5)
```

**Kunpeng.** The cross-build targets AArch64 Linux and TSV110. The [build script](check_kunpeng.py) checks syntax, static analysis, ELF architecture, exported symbols and link dependencies for the CPU and FP64 functions. On a Linux host with the matched tmol headers, Zig and readelf, run `python ports/check_kunpeng.py --archive kunpeng-dev.zip --out kunpeng-check.json`. Execution and timing on physical Kunpeng hardware remain open.
