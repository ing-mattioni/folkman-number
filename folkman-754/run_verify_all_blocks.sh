#!/bin/sh
# Full exact verification: every Fourier block j = 0..381 (about 30-60 minutes).
set -e
cd "$(dirname "$0")"
mkdir -p out
javac -d out verifier/src/*.java
java -Xmx4g -cp out Verify certificates/cert_Z763_deg148.txt --threads 4 --all-blocks \
     --delete "$(cat certificates/deleted_vertices.txt)"
