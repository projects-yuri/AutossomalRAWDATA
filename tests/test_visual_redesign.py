"""Presentation changes must not mutate estimate values, ordering or trace policy."""
import re
import tomllib
from pathlib import Path
import unittest
from copy import deepcopy
from ancestralidade import SECTIONS, report_sections, render_html, percent, report_rows
from interface import APP_STYLE, BRAND_PURPLE, REPORT_COLORS, TRACE_COLOR
from i18n import translate

def contrast_on_white(hex_color):
    v=[int(hex_color[i:i+2],16)/255 for i in (1,3,5)]
    v=[x/12.92 if x<=.04045 else ((x+.055)/1.055)**2.4 for x in v]
    return 1.05/(.2126*v[0]+.7152*v[1]+.0722*v[2]+.05)

class VisualRedesignTests(unittest.TestCase):
    def test_white_text_contrast_and_unique_palette(self):
        colors=list(REPORT_COLORS.values())+[TRACE_COLOR]
        self.assertEqual(len(colors),len(set(colors)))
        for color in colors:
            self.assertGreaterEqual(contrast_on_white(color),4.5,color)
        self.assertEqual(SECTIONS,REPORT_COLORS)
        self.assertGreaterEqual(contrast_on_white(BRAND_PURPLE),4.5)

    def test_report_remains_simple_and_preserves_percentages(self):
        rows=[dict(source='Península Ibérica',section='Europeu',percent=53),
              dict(source='Bantos Ocidentais',section='Subsaariano',percent=36),
              dict(source='Indígenas Americanos',section='Indígena americano',percent=10.6),
              dict(source='Judeu Ashkenazi',section='Europeu',percent=.4)]
        result=dict(name='Exemplo',rows=rows,warnings=[])
        original=deepcopy(result)
        for lang in ('pt','en','es'):
            report=render_html(result,lang,show_references=False)
            self.assertEqual(len(re.findall(r'class="aa-band"',report)),4)
            self.assertEqual(len(re.findall(r'class="aa-row"',report)),4)
            self.assertIn('aa-report aa-clean',report)
            self.assertIn('aa-haplogroups',report)
            self.assertNotIn('<small>',report)
            self.assertNotIn('<svg',report)
            for source,row in zip(report_rows(result),rows):
                self.assertEqual(source['source'],row['source'])
                self.assertIn(percent(row['percent'],lang),report)
            self.assertIn('>'+translate('Trace',lang)+'</span>',report)
        self.assertEqual(result,original)

    def test_dual_theme_and_live_report(self):
        root = Path(__file__).resolve().parents[1]
        themes = tomllib.loads((root/'.streamlit/config.toml').read_text())['theme']
        self.assertIn('light',themes)
        self.assertIn('dark',themes)
        self.assertEqual(themes['dark']['backgroundColor'],'#0B0B10')
        self.assertIn('sidebar',themes['dark'])
        self.assertIn('light-dark(',APP_STYLE)
        self.assertIn('.aa-report.aa-live',APP_STYLE)
        result = dict(name='<Teste>',rows=[
            dict(source='Península Ibérica',section='Europeu',percent=100)
        ],warnings=[])
        for lang in ('pt','en','es'):
            export = render_html(result,lang,show_references=False)
            live = render_html(result,lang,show_references=False,embedded=True)
            self.assertTrue(export.startswith('<!doctype html>'))
            self.assertNotIn('aa-live',export)
            self.assertTrue(live.startswith('<style>'))
            self.assertIn('aa-report aa-live aa-clean',live)
            self.assertIn('&lt;Teste&gt;',live)
            self.assertNotIn('<Teste>',live)
            self.assertEqual(export.split('<article class="aa-report aa-clean">',1)[1].removesuffix('</html>'),
                             live.split('<article class="aa-report aa-live aa-clean">',1)[1])
