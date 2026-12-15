#!/bin/bash

set -e

python -m pip install --upgrade --break-system-packages pip
python -m pip install --break-system-packages -e .

