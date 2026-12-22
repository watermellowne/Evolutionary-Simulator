
import sys

from setuptools import Extension, setup

if sys.platform == "win32":
    flags = ["/O2", "/fp:precise"]
else:
    flags = ["-O2", "-ffp-contract=off"]

setup(
    ext_modules=[
        Extension("evosim._simd", ["evosim/_simd.c"], extra_compile_args=flags, optional=True)
    ]
)
