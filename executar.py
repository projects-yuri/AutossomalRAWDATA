"""Optional CLI: python executar.py raw.txt --modelo 'Brasil — três fontes amplas'."""
import argparse, json
from pathlib import Path
from ancestralidade import Panel, analyze, export_result

def main():
    parser=argparse.ArgumentParser(description='Ancestralidade Aberta — exploratório')
    parser.add_argument('raw',type=Path)
    parser.add_argument('--nome',default='Minha análise')
    parser.add_argument('--modelo',default='Brasil — detalhado (análise anterior)')
    parser.add_argument('--modelo-json',type=Path)
    parser.add_argument('--saida',type=Path,default=Path('resultados/minha_analise'))
    args=parser.parse_args()
    panel=Panel(Path(__file__).parent/'referencias')
    config=json.loads(args.modelo_json.read_text()) if args.modelo_json else {'sources':panel.models[args.modelo]}
    result=analyze(panel,args.raw.read_bytes(),config['sources'],args.nome,args.raw.name,
        build=str(config.get('build','37')),spacing_cm=config.get('spacing_cm',.02),
        generations=config.get('generations',8),coverage=config.get('reference_min_coverage',.8),progress=print)
    print(export_result(result,args.saida))

if __name__=='__main__':main()
