"""Localize displayed trace labels while preserving weights and source categories."""
from copy import deepcopy
from pathlib import Path
import csv,io,json,tempfile,unittest,zipfile
from unittest.mock import patch
import matplotlib.axes
from ancestralidade import Panel,BRAZIL_NATIVE_JEWISH_CONTROLLED,render_html,export_result,DISPLAY_NOTE
from i18n import translate
ROOT=Path(__file__).resolve().parents[1]
class PortugueseTraceTests(unittest.TestCase):
 def test_all_exports_localize_trace_without_altering_the_result(self):
  p=Panel(ROOT/'referencias');_,_,manifest=p.frequencies(p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED])
  rows=[dict(source=n,section=section,percent=w) for n,section,w in [('Península Ibérica','Europeu',95.),('Indígenas Americanos','Indígena americano',4.6),('Judeu Ashkenazi','Europeu',.4)]]
  for row in rows:
   source=next(s for s in manifest if s['label']==row['source']);row.update(reference_n=source['n'],populations=source['populations'].copy())
  result=dict(name='Exemplo',rows=rows,warnings=[],reference_manifest=manifest,qc=dict(n_snps=1000,n_chromosomes=22),config=dict(sources=p.models[BRAZIL_NATIVE_JEWISH_CONTROLLED]),chromosomes=[])
  original=deepcopy(result)
  for lang,label in [('pt','Traço'),('en','Trace'),('es','Trace')]:
   self.assertEqual(translate('Trace',lang),label)
   page=render_html(result,lang);self.assertIn('>'+label+'</span>',page)
   if lang=='pt':self.assertNotIn('Trace',page);self.assertNotIn('Trace',translate(DISPLAY_NOTE,lang))
   with tempfile.TemporaryDirectory() as tmp,patch.object(matplotlib.axes.Axes,'text',autospec=True) as text:
    archive=export_result(result,Path(tmp)/'report',lang)
    self.assertTrue(any(call.args[3]==label for call in text.call_args_list))
    with zipfile.ZipFile(archive) as z:
     data=json.loads(z.read('resultado.json'));self.assertEqual(data['rows'],rows)
     self.assertEqual(data['display_policy']['trace_label'],label)
     records=list(csv.DictReader(io.StringIO(z.read('percentuais.csv').decode())))
     trace=next(r for r in records if r['source']=='Judeu Ashkenazi')
     self.assertEqual(trace['report_section'],label);self.assertEqual(trace['section'],translate('Europeu',lang))
     self.assertEqual(float(trace['percent']),.4)
  self.assertEqual(result,original)
