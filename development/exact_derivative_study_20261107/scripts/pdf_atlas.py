"""Assemble vector figures and render their actual PDF output for QA."""
from pathlib import Path
import csv, html, json, os, subprocess
from pypdf import PdfReader, PdfWriter
from PIL import Image, ImageDraw

RUN = Path(__file__).resolve().parents[1]
with (RUN / "figures/catalog.csv").open() as f: catalog=list(csv.DictReader(f))
writer=PdfWriter()
preview=RUN/"checks/pdf_previews"
preview.mkdir(exist_ok=True)
font_cache=RUN/"checks/font_cache";font_cache.mkdir(exist_ok=True)
font_config=RUN/"checks/fontconfig.xml"
font_config.write_text('<?xml version="1.0"?>\n<fontconfig><dir>/System/Library/Fonts</dir>'
    '<dir>/Library/Fonts</dir><cachedir>'+html.escape(str(font_cache))+'</cachedir>'
    '<config><rescan><int>0</int></rescan></config></fontconfig>\n')
render_env=dict(os.environ,FONTCONFIG_FILE=str(font_config),XDG_CACHE_HOME=str(font_cache))
records=[]
for item in catalog:
    path=RUN/"figures"/item['pdf']
    reader=PdfReader(path)
    if len(reader.pages)!=1: raise ValueError(f"Expected one figure per PDF: {path}")
    page=reader.pages[0]
    if abs(float(page.mediabox.width)/72-float(item['width_inches']))>0.01: raise ValueError("PDF width mismatch")
    if abs(float(page.mediabox.height)/72-float(item['height_inches']))>0.01: raise ValueError("PDF height mismatch")
    if not (page.extract_text() or '').strip(): raise ValueError(f"Missing figure text: {path}")
    writer.append(reader,import_outline=False)
    prefix=preview/path.stem
    subprocess.run(["pdftoppm","-r","65","-singlefile","-png",str(path),str(prefix)],env=render_env,check=True)
    records.append({"file":item['pdf'],"pages":1,"width_inches":float(page.mediabox.width)/72,
                    "height_inches":float(page.mediabox.height)/72,"rendered_preview":str(prefix.with_suffix('.png').relative_to(RUN))})
writer.add_metadata({"/Title":"MCC exact empirical derivative simulation: figure atlas",
                     "/Subject":"Fixed-budget paired simulation study; see accompanying report for denominators and uncertainty"})
with (RUN/"figures/figure_atlas.pdf").open('wb') as f: writer.write(f)
assert len(PdfReader(RUN/"figures/figure_atlas.pdf").pages)==len(catalog)
thumbs=[]
for item,record in zip(catalog,records):
    im=Image.open(RUN/record['rendered_preview']).convert('RGB')
    im.thumbnail((690,420))
    tile=Image.new('RGB',(720,465),'white')
    tile.paste(im,((720-im.width)//2,25))
    ImageDraw.Draw(tile).text((12,445),item['pdf'],fill='black')
    thumbs.append(tile)
cols=2;rows=(len(thumbs)+cols-1)//cols
sheet=Image.new('RGB',(cols*720,rows*465),'#dce4eb')
for i,tile in enumerate(thumbs):sheet.paste(tile,((i%cols)*720,(i//cols)*465))
sheet.save(RUN/"checks/figure_contact_sheet.png")
(RUN/"checks/pdf_validation.json").write_text(json.dumps(records,indent=2)+"\n")
print(f"Assembled {len(catalog)} vector figures and rendered all PDFs")
