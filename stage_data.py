#!/usr/bin/env python3

import argparse
import os
import shutil
from glob import glob
from validate_yaml import OmicsMetadata

def move_data(source, dest):
    if not os.path.isdir(dest):
        raise NotADirectoryError(filename=dest)
    print("Moving data from '" + source + "' to '" + dest + "'...")
    entries = os.listdir(source)
    for entry in entries:
        path = os.path.join(dest, entry)
        if os.path.exists(path):
            print("File or directory already exists:", path, "- skipping")
            continue
        shutil.move(os.path.join(source, entry), path)

def convert_yaml(dir):
    print("Converting YAML files to JSON...")
    # with Python 3.10 or later, could use 'root_dir' argument to glob...
    yamls = glob(os.path.join(dir, "**", "*.yaml"), recursive=True)
    yamls += glob(os.path.join(dir, "**", "*.yml"), recursive=True)
    for yaml in yamls:
        json = os.path.splitext(yaml)[0] + ".json"
        if not os.path.exists(json):
            # convert YAML file to JSON:
            try:
                meta = OmicsMetadata(yaml)
                meta.export_json(json)
            except Exception as err:
                print("Error during conversion of '" + yaml + "' to JSON:", err)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Move data for StormMine to destination directory and convert YAML metadata files to JSON")
    parser.add_argument("source", help="Source directory")
    parser.add_argument("dest", help="Destination directory")
    args = parser.parse_args()
    move_data(args.source, args.dest)
    convert_yaml(args.dest)
    print("Finished.")
