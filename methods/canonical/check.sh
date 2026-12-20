set -eu
g++ -O3 -march=native -std=c++17 pmr.cpp -o pmr
g++ -O3 -march=native -std=c++17 -DSUMMED pmr.cpp -o trace
g++ -O3 -march=native -std=c++17 -DSUMMED -DFACTOR pmr.cpp -o factor
g++ -O3 -march=native -std=c++17 cycle.cpp -o cycle
g++ -O3 -march=native -std=c++17 weights.cpp -o weights
g++ -O3 -march=native -std=c++17 shuffles.cpp -o shuffles
g++ -O3 -march=native -std=c++17 -DHEN_UPMR pmr.cpp -o hen
g++ -O3 -march=native -std=c++17 -DHEN_UPMR -DREBUILD_OPITZ pmr.cpp -o opitz
g++ -O3 -march=native -std=c++17 word_test.cpp -o word_test
