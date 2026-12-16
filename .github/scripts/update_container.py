"""Set a new container version in all files that contain it.

Usage: update_container.py <image> <old tag> <new tag> <log message>
"""

import sys
from pathlib import Path

image, old, new, message = sys.argv[1:]

for name in ["nextflow.config", "nextflow_schema.json"]:
    path = Path(name)
    text = path.read_text()
    if text.count(f"{image}:{old}") != 1:
        sys.exit(f"Expected {image}:{old} exactly once in {name}")
    path.write_text(text.replace(f"{image}:{old}", f"{image}:{new}"))

# New entry on top of the existing ones
path = Path("CONTAINERLOG.md")
before, latest, after = path.read_text().partition("**v")
if not latest:
    sys.exit("No existing version found in CONTAINERLOG.md")
path.write_text(f"{before}**{new}:**\n- {message}\n\n{latest}{after}")
