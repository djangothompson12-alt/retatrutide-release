#!/bin/sh
# Full dry run on fake photos with a known answer (D = 4.5e-10). Run from the project folder.
set -e
rm -rf tests/fake
python tests/make_fake_photos.py tests/fake
cd tests/fake
PYTHONPATH=../.. python ../../analyse_group_photos.py
PYTHONPATH=../.. python ../../pk_model.py
echo "Compare the fitted D values above with tests/fake/true_D.csv"
