@echo off
rem Quick exact verification of F_e(3,3;4) <= 754 (one block per symmetry orbit).
cd /d "%~dp0"
if not exist out mkdir out
javac -d out verifier\src\*.java || exit /b 1
set /p DEL=<certificates\deleted_vertices.txt
java -Xmx4g -cp out Verify certificates\cert_Z763_deg148.txt --threads 4 --delete %DEL%
