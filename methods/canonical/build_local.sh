set -eu
g++ -O3 -march=native -std=c++17 local.cpp -o local
g++ -O3 -march=native -std=c++17 -DRAW local.cpp -o bridge
g++ -O3 -march=native -std=c++17 -DHEN_UPMR -DROOT_HEAT pmr.cpp -o heat
g++ -O3 -march=native -std=c++17 heat_test.cpp -o heat_test
