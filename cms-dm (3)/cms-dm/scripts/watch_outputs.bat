@echo off
:loop
cls
echo Checking output files at %time%...
echo.
docker exec 1d1c7348785899ef08d3d1078f6f93d27432beaaf9be6831e66b62963590ca2f ls -lh /code/cms-dm/outputs/DerivedFeatures_part_*.root 2>nul
echo.
echo Press Ctrl+C to stop watching
timeout /t 10 /nobreak >nul
goto loop
