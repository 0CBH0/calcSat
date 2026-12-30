"""Keep metadata readable by setuptools on Python 3.6 and newer."""
import re
from pathlib import Path

from setuptools import setup


def read_file(name):
    return Path(__file__).with_name(name).read_text(encoding="utf-8")


if __name__ == "__main__":
    # Read the standalone script's version without importing it during a build.
    version = re.search(r'^__version__ = "([^"]+)"', read_file("bam_saturation.py"), re.MULTILINE)
    setup(
        name="calcSat",
        version=version.group(1),
        description="Estimate sequencing saturation, regional molecular depth and resequencing yield from BAM files",
        long_description=read_file("README.md"),
        long_description_content_type="text/markdown",
        python_requires=">=3.6",
        packages=["calcSat"],
        py_modules=["bam_saturation"],
        install_requires=read_file("requirements.txt").splitlines(),
        entry_points={"console_scripts": ["calcSat=calcSat.__main__:main"]},
    )
