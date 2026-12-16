@echo off
setlocal EnableExtensions
REM Basecalling of ONT POD5 files using Dorado on Windows.
REM
REM WORKED EXAMPLE: MG63_P5 (MG-63, passage 5) was used as the example
REM for describing basecalling and FASTQ generation in the thesis.
REM The executable, model, POD5 path and options are based on the recorded
REM Dorado command in the MG63_P5 BAM header.
REM
REM INPUT: ONT POD5 files and the installed HAC v5.0.0 model.
REM OUTPUT: An unaligned basecalled BAM and a separate Dorado log.
REM The BAM/log output names below follow the simple project naming scheme.
REM They do not establish the original Windows output filename.

REM The script uses the recorded Dorado 0.7.3 Windows installation.
set "DORADO=C:\Dorado\dorado-0.7.3-win64\bin\dorado.exe"
set "MODEL=C:\Dorado\dorado-0.7.3-win64\bin\dna_r10.4.1_e8.2_400bps_hac@v5.0.0"

REM The mixed-case Windows folder and pod5_skip path reproduce the BAM header.
REM The folder name does not, by itself, explain the composition of its files.
set "POD5=C:\Dorado\dorado-0.7.3-win64\bin\MG63_p5\pod5_skip"
set "OUTPUT_DIR=C:\Dorado\dorado-0.7.3-win64\bin\MG63_p5"
set "SAMPLE=MG63_P5"
set "BAM=%OUTPUT_DIR%\%SAMPLE%_ONT_basecalled.bam"
set "LOG=%OUTPUT_DIR%\%SAMPLE%_ONT_dorado.log"

REM Missing software or inputs cause the script to stop before basecalling.
if not exist "%DORADO%" (
  echo Dorado executable not found: %DORADO%
  exit /b 1
)
if not exist "%MODEL%\" (
  echo Model directory not found: %MODEL%
  exit /b 1
)
if not exist "%POD5%\" (
  echo POD5 directory not found: %POD5%
  exit /b 1
)
if not exist "%OUTPUT_DIR%\" mkdir "%OUTPUT_DIR%"

REM An existing BAM is retained rather than overwritten, including an incomplete BAM.
if exist "%BAM%" (
  echo Existing BAM retained; basecalling not started: %BAM%
  exit /b 1
)

REM The basecaller command converts electrical signals into sequences and quality scores.
REM The recorded model is DNA R10.4.1/E8.2, 400 bases per second, HAC v5.0.0.
REM cuda:all makes the available CUDA GPUs accessible to Dorado.
REM -v adds progress and diagnostic information to the log.
REM Standard output is binary BAM; diagnostic output is saved separately.
REM No reference genome is supplied, so the resulting BAM is unaligned.
REM This is the recorded basecaller command, not the duplex command.
"%DORADO%" basecaller "%MODEL%" "%POD5%" --device cuda:all -v > "%BAM%" 2> "%LOG%"

REM The return code is recorded immediately after Dorado finishes.
set "STATUS=%ERRORLEVEL%"
echo Dorado exit code: %STATUS%
exit /b %STATUS%
