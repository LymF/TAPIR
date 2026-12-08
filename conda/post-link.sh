#!/bin/bash
# ViralQuest 3 is not bundled; tell the user how to get it.
cat >> "${PREFIX}/.messages.txt" <<'MSG'
TAPIR needs ViralQuest 3 (dev branch, 3.1.0), which is installed separately.
See the "Installing ViralQuest 3" section of the TAPIR README:
https://github.com/LymF/TAPIR#installing-viralquest-3
MSG
