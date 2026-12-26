"""Optional CLI for a preset or an imported JSON recipe."""
import argparse, json
from pathlib import Path
from ancestralidade import Panel, BRAZIL_NO_RECENT, analyze, export_result
from modelos import validate_config
import perfis as pf

def main():
    parser=argparse.ArgumentParser(description='yAdmixture')
    parser.add_argument('raw',type=Path)
    parser.add_argument('--nome',default='Minha análise')
    parser.add_argument('--modelo',default=BRAZIL_NO_RECENT)
    parser.add_argument('--perfil',choices=pf.available_profiles(BRAZIL_NO_RECENT),default='base')
    parser.add_argument('--modelo-json',type=Path)
    parser.add_argument('--saida',type=Path,default=Path('resultados/minha_analise'))
    args=parser.parse_args()
    panel=Panel(Path(__file__).parent/'referencias')
    if args.modelo_json:
        payload=json.loads(args.modelo_json.read_text(encoding='utf-8-sig'))
    else:
        if args.modelo not in panel.models:parser.error('Modelos disponíveis\n'+'\n'.join(panel.models))
        if args.perfil not in pf.available_profiles(args.modelo):
            parser.error('Perfil incompatível com o modelo selecionado.')
        recipe,sizes=pf.profile_sources(panel,args.modelo,args.perfil)
        payload=dict(sources=recipe,sample_sizes=sizes,profile=args.perfil)
    config=validate_config(panel,payload)
    result=analyze(panel,args.raw.read_bytes(),config['sources'],args.nome,args.raw.name,
        build=config['build'],spacing_cm=config['spacing_cm'],generations=config['generations'],
        coverage=config['reference_min_coverage'],progress=print,snp_mode=config.get('snp_mode'),
        **pf.options_for(config))
    print(export_result(result,args.saida))

if __name__=='__main__':main()
