"""Drawing primitives for the optional print layouts."""
import base64
from io import BytesIO
from xml.sax.saxutils import escape

import pymupdf
from PIL import Image
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


def register_fonts(folder):
    """Use the caller's local Arial fonts. No fonts are distributed here."""
    for name, filename in [('Arial', 'arial.ttf'), ('ArialItalic', 'ariali.ttf')]:
        path = folder / filename
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}. Supply --fonts with the Arial directory.")
        pdfmetrics.registerFont(TTFont(name, str(path)))


def n(v):
    return ('%.5f' % float(v)).rstrip('0').rstrip('.') or '0'


def color(v):
    return tuple((int(v[i:i + 2], 16) / 255 for i in (1, 3, 5)))


class Art:
    """Write SVG and PDF primitives in the same top-left coordinate system."""


    def __init__(self, folder, name, box, mult=1):
        x, y, w, h = box
        self.path = folder / name
        self.mult = mult
        scale = 72 / 254 * mult
        self.svg = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{n(w * mult / 10)}mm" height="{n(h * mult / 10)}mm" viewBox="{n(x)} {n(y)} {n(w)} {n(h)}" overflow="hidden">', f'<title>{escape(name)}</title>']
        self.c = c = canvas.Canvas(str(self.path) + '.pdf', pagesize=(scale * w, scale * h), pageCompression=1, invariant=1)
        c.setTitle(name)
        c.setAuthor('')
        c.scale(scale, scale)
        c.translate(-x, h + y)
        c.scale(1, -1)


    def group(self, tag, clip=None, x=0, y=0, r=0):
        c = self.c
        c.saveState()
        c.translate(x, y)
        c.rotate(r)
        cl = ''
        if clip:
            a, b, w, h = clip
            self.svg.append(f'<defs><clipPath id="clip-{tag}"><rect x="{n(a)}" y="{n(b)}" width="{n(w)}" height="{n(h)}"/></clipPath></defs>')
            cl = f' clip-path="url(#clip-{tag})"'
            p = c.beginPath()
            p.rect(*clip)
            c.clipPath(p, stroke=0)
        self.svg.append(f'<g id="{tag}"{cl} transform="translate({n(x)} {n(y)}) rotate({r})">')


    def end(self):
        self.svg.append('</g>')
        self.c.restoreState()


    def line(self, x, y, xx, yy, **kw):
        self.poly([(x, y), (xx, yy)], **kw)


    def poly(self, points, col='#000000', lw=2, dash=(), cap='butt'):
        da = ' stroke-dasharray="' + ' '.join((n(v) for v in dash)) + '"' if dash else ''
        pts = ' '.join((n(x) + ',' + n(y) for x, y in points))
        self.svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{n(lw)}" stroke-linecap="{cap}" stroke-linejoin="round"{da}/>')
        c = self.c
        p = c.beginPath()
        p.moveTo(*points[0])
        for x, y in points[1:]:
            p.lineTo(x, y)
        c.setStrokeColorRGB(*color(col))
        c.setLineWidth(lw)
        c.setLineCap(1 if cap == 'round' else 0)
        c.setLineJoin(1)
        c.setDash(list(dash))
        c.drawPath(p)


    def circle(self, x, y, r, fill, stroke='#ffffff', lw=1.4):
        self.svg.append(f'<circle cx="{n(x)}" cy="{n(y)}" r="{n(r)}" stroke="{stroke}" stroke-width="{n(lw)}" fill="{fill}"/>')
        c = self.c
        c.setFillColorRGB(*color(fill))
        c.setStrokeColorRGB(*color(stroke))
        c.setLineWidth(lw)
        c.setDash([])
        c.circle(x, y, r, stroke=1, fill=1)


    def text(self, x, y, s, size=22, align='middle', col='#000000', rot=0, italic=False):
        font = 'ArialItalic' if italic else 'Arial'
        style = 'italic' if italic else 'normal'
        self.svg.append(f'<text transform="translate({n(x)} {n(y)}) rotate({rot})" font-family="Arial, Helvetica, sans-serif" font-style="{style}" font-size="{n(size)}" text-anchor="{align}" fill="{col}">{escape(s)}</text>')
        c = self.c
        c.saveState()
        c.translate(x, y)
        c.rotate(rot)
        c.scale(1, -1)
        c.setFillColorRGB(*color(col))
        c.setFont(font, size)
        fn = {'middle': c.drawCentredString, 'end': c.drawRightString, 'start': c.drawString}[align]
        fn(0, 0, s)
        c.restoreState()


    def raster(self, rgb, x, y, w, h):
        buf = BytesIO()
        Image.fromarray(rgb).save(buf, format='PNG')
        data = buf.getvalue()
        uri = 'data:image/png;base64,' + base64.b64encode(data).decode()
        self.svg.append(f'<image x="{n(x)}" y="{n(y)}" width="{n(w)}" height="{n(h)}" xlink:href="{uri}" preserveAspectRatio="none"/>')
        c = self.c
        c.saveState()
        c.translate(x, y + h)
        c.scale(1, -1)
        c.drawImage(ImageReader(BytesIO(data)), 0, 0, w, h)
        c.restoreState()


    def save(self):
        self.c.showPage()
        self.c.save()
        (self.path.parent / (self.path.name + '.svg')).write_text('\n'.join(self.svg + ['</svg>']), encoding='utf8')
        dpi = 254 * (3 if self.path.stem.endswith('_layout') else 4) / self.mult
        with pymupdf.open(self.path.with_suffix('.pdf')) as doc:
            pix = doc[0].get_pixmap(matrix=pymupdf.Matrix(dpi / 72, dpi / 72), alpha=True)
            pix.set_dpi(round(dpi), round(dpi))
            pix.save(self.path.with_suffix('.png'))
