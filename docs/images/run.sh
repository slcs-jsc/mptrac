#! /bin/bash

# Render the MPTRAC module diagram for the documentation.

dot -Tpng mptrac_modules.dot -o mptrac_modules.png
dot -Tpdf mptrac_modules.dot -o mptrac_modules.pdf
