@echo off
rem Full exact verification: every Fourier block j = 0..381 (about 30-60 minutes).
cd /d "%~dp0"
if not exist out mkdir out
javac -d out verifier\src\*.java || exit /b 1
set /p DEL=<certificates\deleted_vertices.txt
java -Xmx4g -cp out Verify certificates\cert_Z763_deg148.txt --threads 4 --all-blocks --delete %DEL%
