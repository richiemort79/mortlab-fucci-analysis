#!/usr/bin/env python3
"""Write a .js copy of every example CSV, so the examples load when index.html is opened from disk (file://), where
browsers block reading other files. Run it again whenever an example changes:  python3 tools/example_scripts.py"""
import json, pathlib
root = pathlib.Path(__file__).resolve().parent.parent / 'examples'
for f in sorted(root.rglob('*.csv')):
    f.with_suffix('.js').write_text(f'(window.EXAMPLES = window.EXAMPLES || {{}})[{json.dumps(f.name)}] = {json.dumps(f.read_text())};\n')
    print(f.with_suffix('.js').relative_to(root.parent))
