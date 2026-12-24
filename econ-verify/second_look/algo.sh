set -e
gcc -O3 -ffast-math algo.c -o /tmp/algo -lm
/tmp/algo 200 4e-6 1 0 0
/tmp/algo 100 1e-6 1 0 0
/tmp/algo 100 4e-6 1 0 1
/tmp/algo 100 4e-6 1.2 0 0
/tmp/algo 100 4e-6 1 .1 0
/tmp/algo 100 4e-6 1 .3 0
