#!/bin/bash
# Copyright © 2018-2026 Météo-France and CNRS (CNRM). SPDX-License-Identifier: CECILL-C
# OPERADAR is governed by the CeCILL-C licence: see LICENCE.txt and NOTICE.md at the root of the repository.

# Change param in TmatParam files

#initialname="improved"
#newname="David2026PhD"

initialname="elev90"
newname="vertical"


# Loop through all files in current directory
for file in *; do
    # Check if file name contains the initial name
    if [[ "$file" == *"$initialname"* ]]; then
        # Replace the initial name with new name
        new_filename="${file//${initialname}/${newname}}"
        # Rename the file
        mv "$file" "$new_filename"
        echo "Renamed: $file -> $new_filename"
    fi
done