"""Static project showcase structure and GitHub Pages workflow checks."""
from html.parser import HTMLParser
from pathlib import Path
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / 'docs'


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.images = []
        self.ids = set()
        self.headings = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if 'id' in attrs:
            self.ids.add(attrs['id'])
        if tag == 'a':
            self.links.append(attrs.get('href', ''))
        if tag == 'img':
            self.images.append(attrs)
        if tag in ('h1', 'h2'):
            self.headings.append(tag)


def test_showcase_assets_and_internal_links():
    page = Page()
    page.feed((DOCS / 'index.html').read_text(encoding='utf-8'))
    assert page.headings.count('h1') == 1
    assert {'main', 'mission', 'results', 'method'}.issubset(page.ids)
    assert all(link[1:] in page.ids for link in page.links if link.startswith('#'))
    for asset in [DOCS / 'showcase.css', DOCS / 'showcase.js', DOCS / 'images/orbit-icon.svg']:
        assert asset.is_file()
    for image in page.images:
        assert (DOCS / image['src']).is_file()
        assert image.get('alt') and image.get('width') and image.get('height')
    for file in (DOCS / 'images').glob('*.svg'):
        ET.parse(file)
    assert (DOCS / '.nojekyll').is_file()


def test_showcase_labels_and_accessibility():
    html = (DOCS / 'index.html').read_text(encoding='utf-8')
    assert 'lang="en"' in html
    assert 'Skip to content' in html
    assert 'aria-pressed' in html
    assert 'prefers-reduced-motion' in (DOCS / 'showcase.css').read_text(encoding='utf-8')
    for label in ('36', '08', '12', '00', 'synthetic', 'not real TESS', 'not a calibrated false-alarm probability'):
        assert label.lower() in re.sub('<[^>]+>', '', html).lower()
    assert 'https://github.com/Avinashistoocool/TESS-Transit-Detection' in html
    assert 'https://doi.org/10.1051/0004-6361:20020802' in html


def test_interactive_measured_data_matches_python_report():
    import json
    html = (DOCS / 'index.html').read_text(encoding='utf-8')
    embedded = json.loads(re.search(r'<script id="recovery-data" type="application/json">(.*?)</script>', html, re.S).group(1))
    exported = json.loads((DOCS / 'recovery-data.json').read_text(encoding='utf-8'))
    assert embedded == exported
    assert len(embedded['grid']) == 9 and len(embedded['trials']) == 36
    assert embedded['null']['trials'] == 8 and embedded['null']['false_positives'] == 0
    assert embedded['grid'][3]['recovered'] == 3
    assert embedded['grid'][8]['recovered'] == 4
    assert all(x['interval_low'] < x['interval_high'] for x in embedded['grid'])
    assert 'id="radius"' in html and 'id="period"' in html and 'id="impact"' in html
    assert 'id="scrub"' in html and 'id="play"' in html and 'id="reset"' in html
    assert 'id="light-chart"' in html and 'id="orbit-canvas"' in html
    assert 'id="recovery-grid"' in html


def test_showcase_sitemap_and_robots():
    base = 'https://avinashistoocool.github.io/TESS-Transit-Detection/'
    sitemap = ET.parse(DOCS / 'sitemap.xml').getroot()
    namespace = '{http://www.sitemaps.org/schemas/sitemap/0.9}'
    assert sitemap.tag == namespace + 'urlset'
    assert [loc.text for loc in sitemap.iter(namespace + 'loc')] == [base]
    assert 'Sitemap: ' + base + 'sitemap.xml' in (DOCS / 'robots.txt').read_text(encoding='utf-8')


def test_pages_workflow_and_project_relative_assets():
    workflow = (ROOT / '.github/workflows/pages.yml').read_text(encoding='utf-8')
    for action in ('actions/configure-pages@v5', 'actions/upload-pages-artifact@v3', 'actions/deploy-pages@v4'):
        assert action in workflow
    assert 'workflow_dispatch:' in workflow
    assert 'pages: write' in workflow and 'id-token: write' in workflow
    assert 'path: docs' in workflow
    html = (DOCS / 'index.html').read_text(encoding='utf-8')
    for asset in re.findall(r'(?:href|src)="([^"#]+)"', html):
        if not asset.startswith('http'):
            assert not asset.startswith('/')
            assert (DOCS / asset).is_file()
