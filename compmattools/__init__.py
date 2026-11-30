"""CompMatTools: catalogue of research scripts for VASP, ORCA, Gaussian and HPC benchmarking.

The scripts are standalone files. Each one also loads as a module without running
anything, so its functions can be called from Python. This package reads catalog.json,
locates the scripts, runs them, and loads them:

    >>> import compmattools
    >>> [t["id"] for t in compmattools.tools(status="ok", code="VASP")][:3]
    >>> compmattools.tool_path("plot_pdos_template")
    >>> bg = compmattools.load_tool("bandgap_collect")   # then call bg.extract_band_gap(...)

From the shell: ``compmattools run <id> -- [args]``.
"""

from .catalog import data_root, load_catalog, load_tool, render_markdown, run_command, tool, tool_path, tools

__all__ = ["data_root", "load_catalog", "load_tool", "render_markdown", "run_command", "tool", "tool_path", "tools"]
__version__ = "0.1.0"
