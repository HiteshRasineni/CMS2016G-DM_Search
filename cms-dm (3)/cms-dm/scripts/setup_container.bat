@echo off
REM Copy necessary files into the container

set CONTAINER_ID=74d1290ba4eac2de63f60c69139c7593fee86b7722ca1f4cde69df106bd77f27

echo Creating directories in container...
docker exec %CONTAINER_ID% bash -c "mkdir -p /code/cms-dm/scripts /code/cms-dm/docs/rootsurl_parts /code/cms-dm/outputs"

echo Copying scripts...
docker cp scripts\run_streaming_pipeline.sh %CONTAINER_ID%:/code/cms-dm/scripts/
docker cp scripts\make_features_streaming.C %CONTAINER_ID%:/code/cms-dm/scripts/
docker cp scripts\json_to_goodlumis.py %CONTAINER_ID%:/code/cms-dm/scripts/

echo Copying processedLumis.json...
docker cp processedLumis.json %CONTAINER_ID%:/code/cms-dm/

echo Copying rootsurl parts...
for /L %%i in (1,1,85) do (
    if %%i LSS 10 (
        docker cp docs\rootsurl_parts\rootsurl_part_0%%i.txt %CONTAINER_ID%:/code/cms-dm/docs/rootsurl_parts/
    ) else (
        docker cp docs\rootsurl_parts\rootsurl_part_%%i.txt %CONTAINER_ID%:/code/cms-dm/docs/rootsurl_parts/
    )
)

echo Setup complete!
pause
