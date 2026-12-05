# Searching for a 45-block (36,6,2) pair covering

The best published covering uses 46 blocks (Arhan Canli). SLIME proved that at least 44 blocks are needed. This repo runs simulated annealing with a prescribed automorphism group (Z2, Z3, Z4, Z5, Z6, Z7, Z9, Z3xZ3, trivial) on free GitHub Actions runners, looking for 45 blocks that cover all 630 pairs.
Any hit is written as `C_36_6_2_45_<group>_<seed>.txt` and checked with `verify.py`. Made by SLIME.
