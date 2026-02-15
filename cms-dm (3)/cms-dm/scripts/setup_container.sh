#!/bin/bash
# Copy necessary files into the container

CONTAINER_ID="1d1c7348785899ef08d3d1078f6f93d27432beaaf9be6831e66b62963590ca2f"

echo "Creating directories in container..."
docker exec $CONTAINER_ID bash -c "mkdir -p /code/cms-dm/scripts /code/cms-dm/docs/rootsurl_parts /code/cms-dm/outputs"

echo "Copying scripts..."
docker cp scripts/run_streaming_pipeline.sh $CONTAINER_ID:/code/cms-dm/scripts/
docker cp scripts/make_features_streaming.C $CONTAINER_ID:/code/cms-dm/scripts/

echo "Copying rootsurl parts..."
for i in {01..20}; do
    docker cp docs/rootsurl_parts/rootsurl_part_${i}.txt $CONTAINER_ID:/code/cms-dm/docs/rootsurl_parts/
    echo "Copied part $i"
done

echo "Setup complete!"
