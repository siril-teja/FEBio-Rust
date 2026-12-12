"""febio_rs: Python driver for the FEBio-Rust febio4 executable.

    import febio_rs as fr
    r = fr.run("model.feb", solver="rust", threads=4, check=True)
    r.summary()   # iterations, reformations, timings
    r.data()      # data blocks written to the log
    r.plot()      # plot file (last state): variables, domains, surfaces
    r.qoi()       # spine quantities of interest: range of motion, IDP, facet forces
    from febio_rs import core
    c = core.solve("model.feb", threads=4)   # Rust core in-process (after core.build())
    c.u, c.steps, c.qoi()
    fr.set_values("model.feb", "stiff.feb", {"Control/time_steps": 20})
    rs = fr.sweep("model.feb", fr.grid({"Control/time_steps": [10, 20]}), "runs", threads=4)

Standard library only, except febio_rs.core (NumPy and the built extension). See
python/README.md.
"""
from .feb import get_value, set_values
from .log import data, summary
from .qoi import compare, qoi, write_record as write_qoi_record
from .run import Result, find_febio, run
from .sweep import grid, sweep
from .xplt import read_xplt

__all__ = ["run", "Result", "find_febio", "summary", "data", "read_xplt", "qoi", "compare", "write_qoi_record",
           "set_values", "get_value", "grid", "sweep"]
__version__ = "0.5.0"
