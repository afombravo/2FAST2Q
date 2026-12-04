from setuptools import setup, find_packages

import re
from os import path
this_directory = path.abspath(path.dirname(__file__))
with open(path.join(this_directory, 'README.md'), encoding='utf-8') as f:
    long_description = f.read()

# Single source of truth for the version: fast2q/config.py
with open(path.join(this_directory, 'fast2q', 'config.py'), encoding='utf-8') as f:
    VERSION = re.search(r'^version = "([^"]+)"', f.read(), re.MULTILINE).group(1)
DESCRIPTION = """A Python3 program that counts sequence occurrences in fastq files."""

setup(
        name="fast2q", 
        version=VERSION,
        author="Afonso M Bravo",
        author_email="<afonsombravo@hotmail.com>",
        url='https://github.com/afombravo/2FAST2Q',
        description=DESCRIPTION,
        long_description=long_description,
        long_description_content_type='text/markdown',
        packages=find_packages(),
        python_requires=">=3.10",
        install_requires=[
            "numpy>=1.21.3",
            "matplotlib>=3.5",
            "numba>=0.55",
            "psutil",
            "tqdm>=4.59.0",
            "colorama",
            "isal>=1.9.1",
        ],
        entry_points={
        'console_scripts': [
            '2fast2q=fast2q.fast2q:main',
            ],
        },
        keywords=['CRISPRi', 'CRISPRi-Seq', 'essentiality', "gene fitness","fastq","screening"],
        classifiers= [
            "Development Status :: 6 - Mature",
            "Intended Audience :: Science/Research",
            "Topic :: Scientific/Engineering :: Bio-Informatics",
            "Programming Language :: Python :: 3",
            "Programming Language :: Python :: 3.10",
            "Programming Language :: Python :: 3.11",
            "Programming Language :: Python :: 3.12",
            "Programming Language :: Python :: 3.13",
            "Programming Language :: Python :: 3.14",
            "Operating System :: OS Independent",
        ],
        include_package_data=True,
        package_data={'': ['data/*']},
)
