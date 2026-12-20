set -eu
g++ -O3 -std=c++17 -march=native trial.cpp -o trial
g++ -O3 -std=c++17 -march=native cycle.cpp -o cycle
