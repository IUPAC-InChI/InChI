#!/bin/bash

set -e

apt update
apt install -y doxygen graphviz gdb lcov locales

python -m pip install cmake==3.31.6

# Locales for the GH #100 tests: comma and multi-byte (U+066B) decimal points
localedef -i de_DE -f UTF-8 de_DE.UTF-8
localedef -i ps_AF -f UTF-8 ps_AF.UTF-8
