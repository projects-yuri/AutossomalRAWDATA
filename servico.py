"""Session-local analysis and export. No RAW is cached or written to disk."""
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock
import hashlib, json
from ancestralidade import analyze, export_result
from perfis import options_for

_EXPORT_LOCK=Lock()  # Matplotlib's pyplot state is process-global.


def fingerprint(raw, config, name, simulation=False):
    h=hashlib.sha256(raw)
    h.update(json.dumps(config,ensure_ascii=False,sort_keys=True).encode())
    h.update(str(name).encode());h.update(bytes([bool(simulation)]))
    return h.hexdigest()


def run_analysis(panel, raw, filename, name, config, simulation=False, progress=None, language='pt'):
    result=analyze(panel,raw,config['sources'],name=name,filename=filename,build=config['build'],
                   spacing_cm=config['spacing_cm'],generations=config['generations'],
                   coverage=config['reference_min_coverage'],progress=progress,snp_mode=config.get('snp_mode'),**options_for(config))
    if simulation:
        from haplogrupos import estimate_haplogroups
        result['haplogroups']=estimate_haplogroups('',simulation=True)
        result['simulation']=True
        result['warnings'].insert(0,'DEMONSTRAÇÃO: genótipos simulados sob as hipóteses do próprio modelo; sem significado pessoal.')
    return result,prepare_downloads(result,language=language)


def prepare_downloads(result,language='pt'):
    # Each request gets its own temporary directory. Download bytes survive only
    # in that visitor's session state; all temporary files are removed here.
    with TemporaryDirectory(prefix='rawdata_export_') as tmp:
        folder=Path(tmp)/'analise'
        with _EXPORT_LOCK:
            archive=export_result(result,folder,language=language)
        downloads={p.name:p.read_bytes() for p in folder.iterdir() if p.is_file()}
        downloads['analise.zip']=archive.read_bytes()
    return downloads
