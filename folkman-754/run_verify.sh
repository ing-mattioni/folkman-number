#!/bin/sh
# Quick exact verification of F_e(3,3;4) <= 754 (one block per symmetry orbit).
set -e
cd "$(dirname "$0")"
mkdir -p out
javac -d out verifier/src/*.java
java -Xmx4g -cp out Verify certificates/cert_Z763_deg148.txt --threads 4 \
     --delete "$(cat certificates/deleted_vertices.txt)"
