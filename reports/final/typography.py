"""Shared, embeddable print fonts for the manuscript and its two plots."""

import hashlib
import io
import os
from pathlib import Path
from urllib.request import urlopen

from fontTools import subset
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont

SERIF = 'Noto Serif SC'
SANS = 'Noto Sans SC'
WESTERN = 'Tinos'
BODY_PT = 10.5
WIDTH_CM = 16.3
CACHE = Path(os.getenv('XDG_CACHE_HOME', Path.home() / '.cache')) / 'ai4chem' / 'fonts'
SOURCE = 'https://raw.githubusercontent.com/google/fonts/97b86ff6f36da243cc5de16185f9e82eebec2970/ofl/'
# All faces have OFL 1.1 licences and permit embedding. Never substitute the JP face of a TTC.
FONTS = {
    (SERIF, ''): ('notoserifsc/NotoSerifSC%5Bwght%5D.ttf', '050080d9255a86808f2945bffac582b31ef32bc36411ce29563b4961670c66f9'),
    (SANS, ''): ('notosanssc/NotoSansSC%5Bwght%5D.ttf', 'a3041811a78c361b1de50f953c805e0244951c21c5bd412f7232ef0d899af0da'),
    (WESTERN, 'Regular'): ('tinos/Tinos-Regular.ttf', '60a0e8ef0c04dd5dd69ffe91025fa2ae5836cbd35600a82ba031977557e2cb61'),
    (WESTERN, 'Bold'): ('tinos/Tinos-Bold.ttf', '393269dbab8899f938db19783eca5eac92eb431f7ae0ab45b8349ca895f1a06b'),
    (WESTERN, 'Italic'): ('tinos/Tinos-Italic.ttf', '5942266ed398b155d7dc23e36833e7ec6be988f2439bdbeb8ef1bede808eaa91'),
}


def source_font(family, style):
    url, checksum = FONTS[family, style if family == WESTERN else '']
    path = CACHE / Path(url).name
    if not path.exists():
        with urlopen(SOURCE + url, timeout=90) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != checksum:
            raise ValueError(f'Unexpected font download: {url}')
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != checksum:
        raise ValueError(f'Invalid cached font: {path}')
    return path


def print_font(family, style, text):
    """Freeze a single TrueType weight supported by Word and keep the licence records."""
    font = TTFont(source_font(family, style), recalcTimestamp=False)
    if font['OS/2'].fsType != 0:
        raise ValueError(f'Font embedding restricted: {family}')
    options = subset.Options()
    options.name_IDs += [13, 14, 16, 17, 25]
    options.drop_tables += ['Debg']
    glyphs = subset.Subsetter(options=options)
    glyphs.populate(unicodes=set(range(32, 127)) | set(map(ord, text)))
    glyphs.subset(font)
    if 'fvar' in font:
        instantiateVariableFont(font, {'wght': 700 if style == 'Bold' else 400},
                                inplace=True, updateFontNames=True)
    if font['name'].getDebugName(1) != family or font['name'].getDebugName(2) != style:
        raise ValueError(f'Unexpected font face for {family} {style}')
    data = io.BytesIO()
    font.save(data)
    return data.getvalue()


def plot_style(directory, labels):
    """Use the same physical point size in both plots at the manuscript's printed width."""
    from matplotlib import font_manager, rcParams

    for family in (WESTERN, SERIF):
        path = directory / (family + '.ttf')
        path.write_bytes(print_font(family, 'Regular', labels))
        font_manager.fontManager.addfont(path)
    rcParams.update({'font.family': [WESTERN, SERIF], 'font.size': BODY_PT, 'text.color': 'black',
                     'font.weight': 'normal', 'axes.unicode_minus': False, 'axes.labelcolor': 'black'})
