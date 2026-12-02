# Flag search replay

From this directory, generate the Ree–Tits layout and switch input. The saved first assignment and the classical layout can be checked without an SMT solver.

    python flag_data.py
    python flag_verify.py
    python flag_polynomial.py

To repeat the bounded search, build with a C++17 compiler and the Z3 library, then run from this directory. The saved log records 250 candidates. Replaying the saved assignment avoids dependence on the solver's choice of model.

    c++ -O2 -std=c++17 flag_prefix.cpp -lz3 -o flag_prefix
    ./flag_prefix 250

The earlier search and first-witness export are in flag_search.cpp and flag_first.cpp respectively. The [completion obstruction](../middle_flag_obstruction.md) gives the coverage argument and the next search condition.
