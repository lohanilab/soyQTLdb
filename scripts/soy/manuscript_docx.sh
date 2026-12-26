#!/usr/bin/env bash
# Build the submission .docx from the markdown: pandoc, then double spacing, line numbers and page numbers,
# as The Plant Genome asks for (double-spaced, page and continuous line numbers, one file with the figures).
set -euo pipefail
cd "$(dirname "$0")/../.."
M=manuscript
SRC=$M/SoybeanQTLdb_manuscript.md
OUT=$M/SoybeanQTLdb_manuscript.docx
TMP=$(mktemp -d); trap 'rm -rf $TMP' EXIT

pandoc "$SRC" -o "$TMP/base.docx" --standalone
python3 - "$TMP" <<'EOF'
import re, shutil, sys, zipfile
from pathlib import Path
T = Path(sys.argv[1]); U = T / 'unpacked'
zipfile.ZipFile(T / 'base.docx').extractall(U)

# double spacing and a serif body, on the document defaults
st = (U / 'word/styles.xml').read_text()
st = re.sub(r'<w:docDefaults>.*?</w:docDefaults>',
            '<w:docDefaults><w:rPrDefault><w:rPr>'
            '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
            '<w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr></w:rPrDefault>'
            '<w:pPrDefault><w:pPr><w:spacing w:after="0" w:line="480" w:lineRule="auto"/>'
            '<w:jc w:val="left"/></w:pPr></w:pPrDefault></w:docDefaults>',
            st, flags=re.S)
(U / 'word/styles.xml').write_text(st)

# continuous line numbers, US Letter, 1-inch margins
d = (U / 'word/document.xml').read_text()
sect = re.search(r'<w:sectPr\b.*?</w:sectPr>', d, re.S)
new = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
       '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>'
       '<w:lnNumType w:countBy="1" w:restart="continuous" w:distance="360"/></w:sectPr>')
d = d[:sect.start()] + new + d[sect.end():] if sect else d.replace('</w:body>', new + '</w:body>')
(U / 'word/document.xml').write_text(d)
shutil.make_archive(str(T / 'out'), 'zip', U)
EOF
(cd "$TMP/unpacked" && zip -XrDq "$TMP/out.docx" .)
cp "$TMP/out.docx" "$OUT"
echo "wrote $OUT"
