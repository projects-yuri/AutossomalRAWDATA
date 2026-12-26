"""Streamlit entrypoint: streamlit run app.py."""
from pathlib import Path
from copy import deepcopy
import json
import hashlib
import streamlit as st

st.set_page_config(page_title='yAdmixture · Ancestralidade', page_icon='🧬', layout='wide')
# Send feedback to a new visitor before the data libraries and catalog load.
startup = st.empty()
if 'model_version' not in st.session_state:
    startup.info('yAdmixture · Carregando referências…')

import pandas as pd
from ancestralidade import BRAZIL_NO_RECENT, BRAZIL_RECENT, BRAZIL_CONTROLLED, BRAZIL_OUTLIERS, BRAZIL_RESTRICTED, BRAZIL_NATIVE_JEWISH_CONTROLLED, IMMIGRANT_SOURCE_LABELS, SEPHARDIC_MENA_EUROPE_LABEL, SEPHARDIC_IBERIA_LABEL, SEPHARDIC_IBERIA_REASON, SEPHARDIC_BALKAN_LABEL, LATAM_REFERENCE_NOTE, DISPLAY_NOTE, JEWISH_PROXY_NOTE, report_rows, Panel, SECTIONS, VERSION, simulated_raw, render_html, unpack_raw
import turquia_caucaso as tc
import caribe as cb
import perfis as pf
import editor
import nomes
from cone_sul import CONE_SUL_COLONIAL, CONE_SUL_MODERN, CONE_SUL_MODERN_NOTE, CONE_SUL_NOTE, CONE_SUL_NATIVE_LABEL, MODERN_IMMIGRANT_POOLS
from modelos import configure_population, validate_config, config_bytes, refresh_latam_sources, migrate_preset_sources
from ancestralidade import NATIVE_AMERICAN_POPULATIONS, MAX_SOURCES
from servico import run_analysis, fingerprint, prepare_downloads
from diagnosticos import compare_portugal, compare_bantu, bantu_variants, compare_jewish, jewish_variants, compare_senegambia, senegambia_variants
from revisao_europeia import compare_european, european_variants, conservative_european_sources
from controle_ashkenazi import compare_ashkenazi, ashkenazi_variants
from haplogrupos import estimate_haplogroups, haplogroup_line
from i18n import (LANGUAGES, translate, selection_id, html_translation, BRAZIL_IBERIAN_NOTE,
                  AMAZON_INDEX_NOTE, NATIVE_INDEX_NOTE)
from interface import APP_STYLE, brand_header, sidebar_brand, upload_note
REGIONS = ['Brasil', 'Cone Sul', tc.REGION, cb.REGION]
ROOT = Path(__file__).resolve().parent

@st.cache_resource(show_spinner=False, max_entries=1)
def load_panel(version):
    panel = Panel(ROOT / 'referencias')
    for array in panel.z.values():
        array.setflags(write=False)
    return panel

def replace_sources(sources):
    st.session_state.sources = deepcopy(sources)
    st.session_state.editor_epoch += 1

def restore_selection(panel):
    # The widget value is already replaced when Streamlit runs a callback.
    state = st.session_state
    previous = state.get('last_valid_preset')
    if previous not in panel.models:
        previous = next((key for key, sources in panel.models.items()
                         if sources == state.get('sources')), BRAZIL_NO_RECENT)
    state.preset = previous
    state.model_region = preset_region(previous)
    state.profile_choice = state.get('active_profile', 'base')
    state.selection_recovered = True


def load_preset(panel, profile='base', *, changed=False):
    state = st.session_state
    region = selection_id(state.get('model_region'), REGIONS)
    preset = selection_id(state.get('preset'), regional_models(panel, region))
    if preset is None or profile not in pf.available_profiles(preset):
        return restore_selection(panel)
    state.preset, state.model_region = preset, region
    # Replayed labels must not reset manual edits. The explicit Load button still can.
    if changed and preset == state.get('last_valid_preset'):
        return
    recipe, sizes = pf.profile_sources(panel, preset, profile)
    state.pop('imported_snp_mode', None)
    replace_sources(recipe)
    editor.install_options(profile, sizes)
    state.profile_choice = profile
    state.last_valid_preset = preset
    state.pop('portugal_comparison', None)
    state.result = None
    state.downloads = None
    state.result_fingerprint = None


def select_profile(panel):
    state = st.session_state
    labels = nomes.BR_PROFILES if state.model_region == 'Brasil' else nomes.PROFILES
    profile = selection_id(state.profile_choice, labels, labels)
    if profile is None and labels is nomes.BR_PROFILES:
        profile = selection_id(state.profile_choice, nomes.PROFILES, nomes.PROFILES)
    if profile == state.active_profile:
        state.profile_choice = profile
        return
    load_preset(panel, profile)


def preset_region(preset):
    if preset in cb.PRESETS:
        return cb.REGION
    if preset == tc.MODEL:
        return tc.REGION
    return 'Cone Sul' if preset in (CONE_SUL_COLONIAL,CONE_SUL_MODERN) else 'Brasil'

def regional_models(panel,region):
    return [name for name in panel.models if preset_region(name)==region]

def select_region(panel):
    state = st.session_state
    region = selection_id(state.get('model_region'), REGIONS)
    models = regional_models(panel, region)
    if not models:
        return restore_selection(panel)
    state.model_region = region
    if state.get('last_valid_preset') in models:
        return
    state.preset = models[0]
    load_preset(panel)

def initialize(panel):
    if 'sample_sizes' not in st.session_state or 'active_profile' not in st.session_state:
        editor.install_options()
    if 'sources' not in st.session_state:
        st.session_state.sources = deepcopy(next(iter(panel.models.values())))
    for key, value in dict(editor_epoch=0, upload_epoch=0, result=None, downloads=None, result_fingerprint=None, european_comparison=None, european_comparison_fingerprint=None, ashkenazi_control=None, ashkenazi_control_fingerprint=None, demo_raw=None, input_mode='Meu RAW', sample_name='Minha análise', spacing_cm=pf.SPACING, generations=8, coverage=0.8, build='37').items():
        if key not in st.session_state:
            st.session_state[key] = value
    retired=st.session_state.get('preset',BRAZIL_NO_RECENT)
    resolved = selection_id(retired, panel.models)
    if resolved is not None:
        st.session_state.preset = resolved
    elif st.session_state.get('last_valid_preset') in panel.models:
        restore_selection(panel)
    else:
        st.session_state.preset=BRAZIL_RECENT if any(s['label'] in IMMIGRANT_SOURCE_LABELS for s in st.session_state.sources) else BRAZIL_NO_RECENT
        if retired=='América Latina — sem fonte italiana':
            st.session_state.preset=BRAZIL_NO_RECENT
            replace_sources(panel.models[BRAZIL_NO_RECENT])
        elif retired in ('Norte da África','Oriente Médio — experimental'):
            replace_sources(panel.models[st.session_state.preset])
    st.session_state.model_region=preset_region(st.session_state.preset)
    if st.session_state.get('model_version') != VERSION:
        updated = migrate_preset_sources(panel, st.session_state.sources, st.session_state.get('preset',BRAZIL_NO_RECENT), st.session_state.get('model_version'))
        if (st.session_state.active_profile == 'custom'
                and st.session_state.get('model_version') in ('1.48.0', '1.48.1')):
            updated = st.session_state.sources
        if updated != st.session_state.sources:
            st.session_state.sources = updated
            st.session_state.editor_epoch += 1
        st.session_state.result = None
        st.session_state.downloads = None
        st.session_state.result_fingerprint = None
        st.session_state.bantu_comparison = None
        st.session_state.bantu_comparison_fingerprint = None
        st.session_state.senegambia_comparison = None
        st.session_state.senegambia_fingerprint = None
        st.session_state.jewish_comparison = None
        st.session_state.jewish_comparison_fingerprint = None
        st.session_state.european_comparison = None
        st.session_state.european_comparison_fingerprint = None
        st.session_state.ashkenazi_control = None
        st.session_state.ashkenazi_control_fingerprint = None
        st.session_state.model_version = VERSION


def select_uploaded():
    st.session_state.input_mode = 'Meu RAW'

def load_demo(panel):
    st.session_state.demo_raw = simulated_raw(panel)
    st.session_state.input_mode = 'Demonstração'
    st.session_state.sample_name = 'Demonstração simulada'
    if st.session_state.get('active_profile') in pf.TRIALS:
        # Loading simulated data should retain the experiment.
        st.session_state.result = st.session_state.downloads = None
        st.session_state.result_fingerprint = None
        st.session_state.pop('portugal_comparison', None)
        return
    st.session_state.preset = BRAZIL_NO_RECENT
    st.session_state.model_region = 'Brasil'
    load_preset(panel)

def clear_session():
    st.session_state.pop('portugal_comparison', None)
    for key in list(st.session_state):
        if key.startswith('raw_upload_'):
            del st.session_state[key]
    st.session_state.upload_epoch += 1
    st.session_state.result = None
    st.session_state.downloads = None
    st.session_state.result_fingerprint = None
    st.session_state.bantu_comparison = None
    st.session_state.bantu_comparison_fingerprint = None
    st.session_state.jewish_comparison = None
    st.session_state.jewish_comparison_fingerprint = None
    st.session_state.senegambia_comparison = None
    st.session_state.senegambia_fingerprint = None
    st.session_state.european_comparison = None
    st.session_state.european_comparison_fingerprint = None
    st.session_state.ashkenazi_control = None
    st.session_state.ashkenazi_control_fingerprint = None
    st.session_state.demo_raw = None
    st.session_state.input_mode = 'Meu RAW'
    st.session_state.sample_name = 'Minha análise'

def show_lineage_details(lineages,t):
    st.caption(t('A resolução depende dos SNPs medidos no arquivo. As árvores paternas são comparadas separadamente; ausência de marcador não confirma subclado.'))
    rows=[]
    def lineage_value(row):
        fallback={'inconclusive':'Inconclusivo','simulation':'Não aplicável','unavailable':'Não disponível','unsupported_build':'Build não suportado'}.get(row.get('status'),'Dados insuficientes')
        return row.get('haplogroup') or t(fallback)
    for key,label in [('paternal','Paterna'),('maternal','Materna')]:
        h=lineages.get(key,{})
        scope={'broad_only':'Amplo','supported_parent':'Ramo ancestral'}.get(h.get('resolution_scope'),'Conforme os SNPs medidos')
        if h.get('resolution_guard'):scope='Ramo comum'
        if not h.get('haplogroup'):scope='—'
        rows.append({t('Linhagem'):t(label),t('Haplogrupo'):lineage_value(h),
            t('Árvore'):h.get('tree','PhyloTree 17-FU1' if key=='maternal' and h.get('reference') else '—'),
            t('Posições lidas'):h.get('qc',{}).get('called_positions',0),
            t('SNPs informativos'):h.get('informative_positions',0),
            t('Marcadores de suporte'):len(h.get('supporting_positions',[])),
            t('Alcance'):t(scope)})
    st.dataframe(pd.DataFrame(rows),hide_index=True,width='stretch')
    comparisons=lineages.get('paternal',{}).get('analyses',{})
    if comparisons:
        st.dataframe(pd.DataFrame([{t('Árvore'):label,t('Haplogrupo'):lineage_value(r),
            t('SNPs informativos'):r.get('informative_positions',0),t('Marcadores de suporte'):len(r.get('supporting_positions',[]))}
            for label,r in comparisons.items()]),hide_index=True,width='stretch')
    comparison=lineages.get('paternal',{}).get('tree_comparison')
    if comparison=='both_supported':
        st.caption(t('As duas árvores paternas sustentam uma estimativa. Os nomes dos ramos podem variar.'))
    elif comparison=='single_tree_support':
        st.caption(t('Apenas uma árvore paterna sustentou a estimativa. Interprete o subclado com cautela.'))
    partial=lineages.get('paternal',{}).get('partial_subclades',[])
    if partial:
        st.caption(t('Subclados paternos com sinal parcial, sem resolução suficiente para uma chamada:'))
        st.dataframe(pd.DataFrame([{t('Haplogrupo'):r['haplogroup'],t('Marcadores independentes'):r['independent_support']} for r in partial]),hide_index=True,width='stretch')
    missing=lineages.get('maternal',{}).get('untyped_discriminating_positions',[])
    if missing:
        st.caption(t('Posições maternas não medidas que distinguem candidatos: {v0}',v0=', '.join(str(p) for p in missing[:20])+(' …' if len(missing)>20 else '')))

    for key,label in [('paternal','Paterna'),('maternal','Materna')]:
        row=lineages.get(key,{})
        qc=row.get('qc',{})
        reason=row.get('reason')
        if reason in ('incompatible_reference','mt_reference_mismatch'):
            st.warning(t('Referência de coordenadas incompatível. Verifique o build e a referência rCRS do DNA mitocondrial.'))
        elif reason=='build_conflict_or_unsupported':
            if key=='paternal':st.warning(t('Confira o build do arquivo e a versão do genoma selecionada.'))
        elif row.get('status')=='insufficient_data':
            st.caption(t('{v0} · São necessárias pelo menos {v1} posições informativas.',v0=t(label),v1=10 if key=='paternal' else 20))
        elif reason=='ambiguous_branches':
            st.caption(t('Os marcadores maternos não distinguem os ramos candidatos com segurança.'))
        elif reason=='discordant_reference_trees':
            st.warning(t('As árvores paternas indicam ramos incompatíveis.'))
        if row.get('resolution_guard') and row.get('haplogroup'):
            st.caption(t('Um SNP pode mudar a classificação materna. O resultado foi limitado ao ancestral comum.'))
        excluded=sum(qc.get(x,0) for x in ('filtered_rows','low_quality_rows'))
        if excluded:
            st.caption(t('{v0} · {v1} registros VCF excluídos pelos filtros de qualidade.',v0=t(label),v1=excluded))


def show_regional_similarity(result, t):
    st.subheader(t('Índice de semelhança'))
    st.caption(t('A ordem vale dentro de cada fonte. Amostras pequenas podem mudar a classificação.'))
    st.caption(t(cb.STABILITY_NOTE))
    if any(i.get('singleton_islands') for i in result['similarity']['sources'].values()):
        st.caption(t(cb.ISLAND_NOTE))
    control=result['qc'].get('sephardic_control')
    if control:
        st.caption(t(cb.CONTROL_NOTE))
        if control['status']=='inconclusive':
            st.warning(t(cb.CONTROL_FAIL))
        else:
            st.write(f"ΔBIC = {control['delta_bic_reduced_minus_full']:+.2f} · {control['n_snps']} SNPs")
    st.dataframe(pd.DataFrame(tc.similarity_table(result,t)).convert_dtypes(), hide_index=True, width='stretch')


def show_portugal_comparison(panel, raw, filename, result, current, t):
    state = st.session_state
    valid = raw is not None and current == state.result_fingerprint
    with st.expander(t(nomes.TRIAL_COMPARE), expanded=True):
        st.caption(t(nomes.TRIAL_COMPARE_NOTE))
        st.caption(t(nomes.TRIAL_AUDIT))
        if st.button(t(nomes.TRIAL_RUN), disabled=not valid, key='compare_portugal'):
            state.pop('portugal_comparison', None)
            try:
                with st.spinner(t(nomes.TRIAL_COMPARE)+'…'):
                    comparison = compare_portugal(panel, raw, result['config'], filename)
                state.portugal_comparison = (current, comparison)
            except (ValueError, RuntimeError) as exc:
                st.error(t(str(exc)))
        saved = state.get('portugal_comparison')
        if valid and saved and saved[0] == current:
            comparison = saved[1]
            st.caption(t(nomes.TRIAL_COMMON, v0=comparison['n_snps']))
            columns = dict(zip(('portugal','mixed','baseline'),map(t,nomes.TRIAL_COLUMNS)))
            table = [{t('Fonte'):t(r['source']), **{label:round(r[key],2)
                     for key,label in columns.items()}} for r in comparison['rows']]
            st.dataframe(pd.DataFrame(table),hide_index=True,width='stretch')


def app():
    try:
        panel = load_panel(VERSION)
    except (OSError, ValueError, KeyError):
        startup.error('Não foi possível carregar o painel de referências. Confira se a atualização do site terminou.')
        st.button('Tentar novamente')
        return
    startup.empty()
    initialize(panel)
    pending = st.session_state.pop('pending_preset', None)
    if pending in panel.models:
        st.session_state.preset=pending
        st.session_state.model_region=preset_region(st.session_state.preset)
    # A cached tab can send a profile from another region after a deploy.
    state = st.session_state
    state.last_valid_preset = state.preset
    if (state.active_profile not in (*pf.available_profiles(state.preset),'custom')
            or (state.active_profile == pf.PORTUGAL_TRIAL and
                (state.sources,state.sample_sizes) != pf.portugal_trial(panel))
            or (state.active_profile == pf.REGIONAL_TRIAL and
                state.get('regional_preset') != state.preset and
                state.sources != pf.regional_trial(panel,state.preset)[0])):
        load_preset(panel)
        state.selection_recovered = True
    if state.active_profile == pf.REGIONAL_TRIAL:
        state.regional_preset=state.preset
    if 'pending_build' in st.session_state:
        st.session_state.build = st.session_state.pop('pending_build')
    st.markdown(APP_STYLE, unsafe_allow_html=True)
    masthead, locale = st.columns([4, 1], vertical_alignment='center')
    with locale:
        lang = st.selectbox('Idioma / Language / Idioma', list(LANGUAGES), format_func=LANGUAGES.get, key='language')
    t = lambda text, **values: translate(text, lang, **values)
    th = lambda markup: html_translation(markup, lang)
    with locale:
        st.caption(t('Tema: ⋮ → Dark / Light'))
    with masthead:
        st.markdown(brand_header(t('Análise de ancestralidade')), unsafe_allow_html=True)
    with st.sidebar:
        st.markdown(sidebar_brand(), unsafe_allow_html=True)
        st.subheader(t('Seu arquivo de DNA'))
        uploaded = st.file_uploader(t('Enviar RAW'), type=['txt', 'csv', 'tsv', 'vcf', 'gz', 'zip'], key=f'raw_upload_{st.session_state.upload_epoch}', on_change=select_uploaded, help=t('RAW ou VCF de uma pessoa, até 64 MB após descompactar. VCF apenas para haplogrupos.'))
        st.caption(t('O arquivo é processado no servidor durante esta sessão. Não é gravado no GitHub nem incluído nos downloads de resultado.'))
        st.button(t('Carregar demonstração'), on_click=load_demo, args=(panel,), width='stretch')
        st.radio(t('Dados para analisar'), ['Meu RAW', 'Demonstração'], key='input_mode', format_func=t)
        st.selectbox(t('Versão do genoma'), ['37', '38'], key='build', format_func=lambda x: t('GRCh37 / build 37' if x == '37' else 'GRCh38 / build 38 — conversão só para autossômico'), help=t('Haplogrupos aceitam builds 37 e 38. O cálculo autossômico requer build 37.'))
        st.divider()
        st.caption(t('{v0} populações · {v1} SNPs disponíveis', v0=f'{len(panel.catalog)}', v1=f"{panel.manifest['n_snps']:,}"))
        st.button(t('Limpar esta análise'), on_click=clear_session, width='stretch')
        st.caption(t('v{v0} · Modelo exploratório independente', v0=f'{VERSION}'))
    analyze_tab, model_tab, refs_tab, about_tab = st.tabs([t('Analisar DNA'), t('Modelos'), t('Populações de referência'), t('Como funciona')])
    with analyze_tab:
        is_demo = st.session_state.input_mode == 'Demonstração'
        raw = None
        filename = 'raw.txt'
        if is_demo:
            if st.session_state.demo_raw is None:
                st.session_state.demo_raw = simulated_raw(panel)
            raw = st.session_state.demo_raw
            filename = 'DEMONSTRACAO_SIMULADA.txt'
            st.info(t('Demonstração com genótipos simulados. Os valores não pertencem a uma pessoa.'))
        elif uploaded is not None:
            raw = uploaded.getvalue()
            filename = uploaded.name
            st.caption(t('Arquivo carregado: {v0} · {v1} MB', v0=f'{filename}', v1=f'{len(raw) / 1000000.0:.2f}'))
        else:
            st.markdown(upload_note(t('Envie seu RAW na barra lateral ou carregue a demonstração para experimentar.')), unsafe_allow_html=True)
        lineage_only=filename.lower().endswith(('.vcf','.vcf.gz'))
        if lineage_only:
            st.info(t('Para VCF, use Analisar somente haplogrupos.'))
        elif st.session_state.build != '37':
            st.info(t('Haplogrupos aceitam builds 37 e 38. O cálculo autossômico requer build 37.'))
        with st.container(border=True, key='ya_setup'):
            st.subheader(t('Modelo de análise'))
            region_col,model_col=st.columns([1,2])
            with region_col:
                st.selectbox(t('Regiões / Países'),REGIONS,
                    key='model_region',format_func=t,on_change=select_region,args=(panel,))
            with model_col:
                st.selectbox(t('Modelo pronto'),regional_models(panel,st.session_state.model_region),
                    key='preset',format_func=t,on_change=load_preset,args=(panel,),kwargs={'changed':True})
            name_col,profile_col,load_col=st.columns([1.1,1.6,.85],vertical_alignment='bottom')
            with name_col:
                st.text_input(t('Nome no relatório'),max_chars=100,key='sample_name')
            with profile_col:
                # The Portugal-only experiment remains reproducible from saved JSON.
                profiles=[k for k in pf.available_profiles(st.session_state.preset)
                          if k != pf.PORTUGAL_TRIAL or k == st.session_state.active_profile]
                if st.session_state.active_profile=='custom':profiles.append('custom')
                # Resend the active ID even when only its translated label changed.
                st.session_state.profile_choice = st.session_state.active_profile
                labels = nomes.BR_PROFILES if st.session_state.model_region == 'Brasil' else nomes.PROFILES
                st.selectbox(t('Perfil de referências'),profiles,format_func=lambda k, names=labels:t(names[k]),
                    key='profile_choice',on_change=select_profile,args=(panel,),disabled=len(profiles)==1)
            with load_col:
                reload_profile = state.active_profile if state.active_profile in pf.TRIALS else 'base'
                edited = (reload_profile==pf.REGIONAL_TRIAL and
                          (state.weight_caps or state.weighting!='balanced' or
                           (state.sources,state.sample_sizes)!=pf.regional_trial(panel,state.preset)))
                st.button(t(nomes.REGIONAL_RESTORE if edited else 'Carregar modelo'),
                          width='stretch',on_click=load_preset,args=(panel,reload_profile))
            if st.session_state.pop('selection_recovered', False):
                st.warning(t(nomes.SELECTION_WARNING))
            editor.profile_description(panel,t)
        with st.expander(t('Analisar somente haplogrupos · GRCh37/GRCh38'), expanded=lineage_only or st.session_state.build=='38'):
            st.caption(t('Use RAW ou VCF de uma pessoa com chamadas explícitas de Y ou MT. A linhagem materna usa coordenadas rCRS. Posições ausentes ficam sem leitura.'))
            lineage_key=(VERSION,hashlib.sha256(raw).hexdigest(),st.session_state.build,is_demo) if raw is not None else None
            if st.button(t('Analisar somente haplogrupos'),disabled=raw is None,key='lineage_only_run'):
                st.session_state.lineage_only_result=None
                try:
                    with st.spinner(t('Preparando análise…')):
                        lineages=estimate_haplogroups(unpack_raw(raw,filename),build=st.session_state.build,simulation=is_demo)
                    st.session_state.lineage_only_result=dict(key=lineage_key,lineages=lineages)
                except (ValueError,RuntimeError) as e:
                    st.error(t(str(e)))
                except (OSError,EOFError):
                    st.error(t('Não foi possível ler o texto do RAW.'))
            standalone=st.session_state.get('lineage_only_result')
            if standalone and standalone['key']==lineage_key:
                lineages=standalone['lineages']
                st.markdown('**'+haplogroup_line(dict(haplogroups=lineages),lang)+'**')
                show_lineage_details(lineages,t)
                st.json(lineages,expanded=False)
                st.download_button(t('Baixar haplogrupos JSON'),json.dumps(lineages,ensure_ascii=False,indent=2).encode(),'haplogrupos.json','application/json')
        with model_tab:
            with st.container(border=True, key='ya_sources'):
                st.subheader(t('Personalizar modelo'))
                sources_tab, balance_tab, advanced_tab = st.tabs([t('Fontes do modelo'), t('Balanceamento'), t('Configuração avançada')])
                with sources_tab:
                    epoch = f'{st.session_state.editor_epoch}_{lang}'
                    sources = st.session_state.sources
                    before_edit=deepcopy(sources)
                    # Format the shared catalog once per rerun, not once per source.
                    population_labels = editor.unique_labels({
                        p['id']: f"{t(p['label'])} · n={editor.selected_n(panel,p['id'])} [{t(p['region'])}]"
                        for p in panel.catalog})
                    source_cols = st.columns(2)
                    for i, s in enumerate(sources):
                        total = editor.total(panel,s)
                        with source_cols[i % 2], st.expander(t('{v0} · {v1} · {v2} referências', v0=f'{i + 1:02d}', v1=f"{t(s['label'])}", v2=f'{total}')):
                            c1, c2 = st.columns([3, 2])
                            edited_label = c1.text_input(t('Nome da fonte'), value=t(s['label']), max_chars=100, key=f'e{epoch}_s{i}_label')
                            if edited_label != t(s['label']):
                                s['label'] = edited_label
                            s['section'] = c2.selectbox(t('Categoria do relatório'), list(SECTIONS), index=list(SECTIONS).index(s['section']), key=f'e{epoch}_s{i}_section', format_func=t)
                            previous_populations = s['populations'].copy()
                            s['populations'] = st.multiselect(t('Populações desta fonte'), options=[p['id'] for p in panel.catalog], default=s['populations'], key=f'e{epoch}_s{i}_pops', format_func=population_labels.__getitem__, help=t('Digite para buscar. Várias populações selecionadas serão agrupadas em uma única fonte.'))
                            if s['populations'] != previous_populations:
                                # Retain the coverage policy for optional cohorts that are still present.
                                optional=[k for k in s.get('optional_populations',[]) if k in s['populations']]
                                if ((s['label'] == 'Península Ibérica' or state.active_profile==pf.REGIONAL_TRIAL)
                                        and pf.PORTUGAL in s['populations']
                                        and pf.PORTUGAL not in optional):
                                    optional.append(pf.PORTUGAL)
                                if optional and len(optional)<len(s['populations']):s['optional_populations']=optional
                                else:s.pop('optional_populations',None)
                            st.caption(t('{v0} populações · {v1} referências', v0=f"{len(s['populations'])}", v1=f"{editor.total(panel,s)}"))
                            if s['section']=='Indígena americano' and s['populations'] and set(s['populations'])<=set(NATIVE_AMERICAN_POPULATIONS):
                                choices=st.multiselect(t('Frequências publicadas (complementares)'), list(panel.published_catalog),
                                    default=s.get('frequency_supplements',[]), key=f'e{epoch}_s{i}_amazon',
                                    format_func=lambda p: panel.published_catalog[p]['label']+(' · '+t('Experimental') if not panel.published_catalog[p]['default_enabled'] else ''),
                                    help=t('Somente para SNPs publicados; não são genótipos individuais.'))
                                if choices:s['frequency_supplements']=choices
                                else:s.pop('frequency_supplements',None)
                            else:s.pop('frequency_supplements',None)
                            if st.button(t('Remover fonte'), key=f'e{epoch}_s{i}_remove'):
                                editor.custom()
                                replace_sources(sources[:i] + sources[i + 1:])
                                st.rerun()
                    if st.button(t('＋ Adicionar fonte'), disabled=len(sources) >= MAX_SOURCES):
                        editor.custom()
                        replace_sources(sources + [dict(label=f'Nova fonte {len(sources) + 1}', section='Outras referências', populations=[])])
                        st.rerun()
                if sources!=before_edit:
                    editor.custom()
                    editor.prune(panel)
                    st.rerun()
                editor.prune(panel)
                with balance_tab:
                    editor.balance_editor(panel,t)
                with advanced_tab:
                    with st.expander(t('Escolher uma população conhecida · opcional')):
                        st.write(t('Se você conhece uma origem familiar, pode escolher uma referência correspondente. Isso muda as fontes da comparação, sem fixar percentuais.'))
                        with st.form('known_population'):
                            known = editor.unique_labels({p['id']: f"{t(p['label'])} · n={p['n']}" for p in panel.catalog})
                            pop = st.selectbox(t('População conhecida'), list(known), format_func=known.__getitem__, key='known_pop')
                            action = st.radio(t('Como usar'), ['Substituir uma fonte', 'Adicionar fonte separada'], horizontal=True, key='known_action', format_func=t)
                            labels = tuple((t(s['label']) for s in st.session_state.sources))
                            target = st.selectbox(t('Fonte para substituir'), range(len(labels)), format_func=lambda i, labels=labels: labels[i], key='known_target', help=t('Usada apenas quando a ação for substituir uma fonte.')) if st.session_state.sources else None
                            apply_known = st.form_submit_button(t('Aplicar população'))
                        if apply_known:
                            try:
                                sources = configure_population(panel, st.session_state.sources, pop, 'replace' if action == 'Substituir uma fonte' else 'add', target)
                                editor.custom()
                                replace_sources(sources)
                                st.rerun()
                            except ValueError as e:
                                st.error(t(str(e)))
                    with st.expander(t('Guardar ou importar um modelo')):
                        st.caption(t('O JSON contém apenas a escolha de fontes e os parâmetros, sem genótipos.'))
                        imported = st.file_uploader(t('Importar modelo JSON'), type=['json'], key='model_upload')
                        if st.button(t('Aplicar modelo importado'), disabled=imported is None):
                            try:
                                if imported.size > 1000000:
                                    raise ValueError('O modelo JSON deve ter até 1 MB.')
                                config = validate_config(panel, json.loads(imported.getvalue()))
                                replace_sources(config['sources'])
                                st.session_state.imported_snp_mode=config.get('snp_mode',cb.EXPANDED)
                                if config['profile']==pf.REGIONAL_TRIAL:
                                    match,profile=config['regional_preset'],pf.REGIONAL_TRIAL
                                else:
                                    match,profile=pf.match_profile(panel,config['sources'],config['sample_sizes'])
                                editor.install_options(profile,config['sample_sizes'],config['weight_caps'],config['weighting'],match)
                                if match:st.session_state.pending_preset=match
                                elif tc.regional_model(config['sources']):st.session_state.pending_preset=tc.MODEL
                                elif cb.is_caribbean(config['sources']):st.session_state.pending_preset=cb.DOMINICAN if cb.is_dominican(config['sources']) else cb.COLONIAL
                                elif any(s['label']==CONE_SUL_NATIVE_LABEL for s in config['sources']):st.session_state.pending_preset=CONE_SUL_COLONIAL
                                else:st.session_state.pending_preset=BRAZIL_NO_RECENT
                                st.session_state.pending_build = '37'
                                for src, dest in [('build', 'build'), ('spacing_cm', 'spacing_cm'), ('generations', 'generations'), ('reference_min_coverage', 'coverage')]:
                                    if src != 'build':
                                        st.session_state[dest] = config[src]
                                st.rerun()
                            except (ValueError, KeyError, TypeError) as e:
                                st.error(t('Modelo inválido: ' + str(e)))
                    with st.expander(t('Parâmetros avançados')):
                        st.caption(t('O espaçamento reduz redundância entre SNPs. A transição controla a suavização; não data sua mistura.'))
                        c1, c2, c3 = st.columns(3)
                        c1.number_input(t('Espaçamento (cM)'), min_value=0.005, max_value=0.1, step=0.005, format='%.3f', key='spacing_cm')
                        c2.number_input(t('Transição do HMM'), min_value=1, max_value=30, step=1, key='generations')
                        c3.number_input(t('Cobertura mínima'), min_value=0.5, max_value=1.0, step=0.05, key='coverage')
                with st.expander(t('Sobre o modelo selecionado')):
                    if st.session_state.active_profile=='base' and st.session_state.preset in (BRAZIL_NO_RECENT,BRAZIL_RECENT,BRAZIL_CONTROLLED,BRAZIL_OUTLIERS,BRAZIL_RESTRICTED,BRAZIL_NATIVE_JEWISH_CONTROLLED):
                        st.info(t(LATAM_REFERENCE_NOTE))
                        st.caption(t(BRAZIL_IBERIAN_NOTE))
                    if any(s['label']=='Alemanha & Europa Central' for s in st.session_state.sources) and not any(
                            s['label']=='Península Itálica & Mediterrâneo' for s in st.session_state.sources):
                        st.caption(t('Modelo sem fonte italiana: a ausência foi definida na seleção de referências; não é uma estimativa de 0% de origem italiana.'))
                    if st.session_state.active_profile!='base':
                        st.info(t(nomes.profile_detail(st.session_state.active_profile, st.session_state.sources)))
                    elif st.session_state.preset in (CONE_SUL_COLONIAL,CONE_SUL_MODERN):
                        if st.session_state.preset==CONE_SUL_MODERN:
                            st.info(t(CONE_SUL_MODERN_NOTE))
                        st.info(t(CONE_SUL_NOTE))
                    elif st.session_state.preset in cb.PRESETS:
                        st.info(t(cb.model_note(st.session_state.sources)))
                        if st.session_state.preset==cb.MODERN:
                            st.caption(t(cb.MODERN_NOTE))
                    elif st.session_state.preset==tc.MODEL:
                        st.info(t(tc.NOTE))
                    else:
                        st.caption(t(JEWISH_PROXY_NOTE))
        config = dict(version=VERSION, sources=deepcopy(sources), build=st.session_state.build, spacing_cm=st.session_state.spacing_cm, generations=st.session_state.generations, reference_min_coverage=st.session_state.coverage)
        config.update(profile=st.session_state.active_profile,weighting=st.session_state.weighting,
                      sample_sizes=dict(st.session_state.sample_sizes),weight_caps=dict(st.session_state.weight_caps))
        if state.active_profile == pf.REGIONAL_TRIAL:
            config['regional_preset']=state.preset
        if pf.expanded_available(config['sources']):
            config['snp_mode']=st.session_state.get('imported_snp_mode',cb.EXPANDED)
        config_error = None
        try:
            validate_config(panel, config)
        except (ValueError, KeyError, TypeError) as e:
            config_error = str(e)
        with advanced_tab:
            st.download_button(t('Baixar meu modelo JSON'), data=config_bytes(config), file_name='meu_modelo.json', mime='application/json', disabled=config_error is not None)
        with st.container(border=True, key='ya_run'):
            if config_error:
                st.warning(t(config_error))
            action_copy, action_cta = st.columns([3,1], vertical_alignment='center')
            with action_copy:
                st.subheader(t('Gere seu relatório'))
                st.caption(t('Resultados exploratórios, não confirmação de origem familiar.'))
            with action_cta:
                run_clicked = st.button(t('Analisar DNA'), type='primary', width='stretch', disabled=raw is None or lineage_only or config_error is not None)
            if run_clicked:
                st.session_state.pop('portugal_comparison', None)
                st.session_state.bantu_comparison = None
                st.session_state.bantu_comparison_fingerprint = None
                st.session_state.jewish_comparison = None
                st.session_state.jewish_comparison_fingerprint = None
                st.session_state.result = None
                st.session_state.downloads = None
                st.session_state.result_fingerprint = None
                with st.status(t('Preparando análise…'), expanded=True) as status:
                    message = st.empty()
                    try:
                        result, downloads = run_analysis(panel, raw, filename, st.session_state.sample_name, config, simulation=is_demo, progress=lambda text: message.write(t(text)), language=lang)
                        st.session_state.result = result
                        st.session_state.downloads = downloads
                        st.session_state.downloads_language = lang
                        st.session_state.result_fingerprint = fingerprint(raw, config, st.session_state.sample_name, is_demo)
                        status.update(label=t('Análise concluída'), state='complete', expanded=False)
                    except (ValueError, RuntimeError) as e:
                        status.update(label=t('Não foi possível concluir'), state='error', expanded=True)
                        st.error(t(str(e)))
                    except Exception:
                        status.update(label=t('Erro ao analisar'), state='error', expanded=True)
                        st.error(t('O cálculo encontrou um erro inesperado. Revise o formato do RAW e tente com menos fontes.'))
        result = st.session_state.result
        downloads = st.session_state.downloads
        if result is not None and downloads is not None:
            if st.session_state.get('downloads_language') != lang:
                downloads = prepare_downloads(result, language=lang)
                st.session_state.downloads = downloads
                st.session_state.downloads_language = lang
            st.divider()
            st.subheader(t('Seu relatório'))
            current = fingerprint(raw, config, st.session_state.sample_name, is_demo) if raw is not None else None
            if current != st.session_state.result_fingerprint:
                st.warning(t('Os dados ou o modelo mudaram. Este relatório é da análise anterior; clique em Analisar DNA para atualizar.'))
            if result.get('simulation'):
                st.info(t('Resultado de demonstração com genótipos simulados.'))
            c1, c2, c3 = st.columns(3)
            c1.download_button(t('Baixar imagem PNG'), downloads['ancestralidade.png'], 'ancestralidade.png', 'image/png', width='stretch')
            c2.download_button(t('Baixar relatório HTML'), downloads['relatorio.html'], 'relatorio.html', 'text/html', width='stretch')
            c3.download_button(t('Baixar todos os arquivos'), downloads['analise.zip'], 'ancestralidade_resultados.zip', 'application/zip', width='stretch')
            italian_active=any(s['label']==pf.ITALIAN_LABEL or set(s['populations']) & {'Tuscany_TSI.DG','Italian_North.HO','Italian_Calabria.HO','Sicilian.HO','Italian_North_Additional.DG'}
                for s in result['config']['sources'])
            is_tc = tc.regional_model(result['config']['sources'])
            is_caribe = cb.is_caribbean(result['config']['sources'])
            quality=result['qc']
            markers=st.columns(3)
            for col,label,k in zip(markers,('SNPs compatíveis','Com cobertura','SNPs usados'),('harmonized','after_core_coverage','n_snps')):
                col.metric(t(label),format(quality[k],',').replace(',','.' if lang!='en' else ','))
            st.caption(t('Estes SNPs passam pelos filtros de alelos, cobertura, DNA antigo e espaçamento.'))
            for metric in quality.get('reference_metrics', []):
                for pop in metric['populations']:
                    if pop['id'] == pf.PORTUGAL:
                        st.caption(t(nomes.PORTUGAL_COVERAGE, v0=pop['covered_snps'], v1=quality['n_snps']))
            if quality.get('profile') == pf.PORTUGAL_TRIAL:
                st.info(t(nomes.TRIAL_LIMIT))
            elif quality.get('profile') == pf.REGIONAL_TRIAL:
                st.info(t(nomes.REGIONAL_LIMIT))
            if is_caribe:
                is_dom=cb.is_dominican(result['config']['sources'])
                if 'canary_snps' in quality:
                    st.write(t(cb.CANARY_COVERAGE,v0=quality['canary_snps'],v1=quality['n_snps']))
                st.caption(t(cb.DOM_INDEX if is_dom else cb.INDEX_NOTE))
            elif is_tc:
                st.caption(t(tc.NOTE))
            else:
                st.info(t('Este resultado inclui uma fonte italiana.' if italian_active else 'Este resultado não inclui uma fonte italiana.'))
            st.html(render_html(result, language=lang, embedded=True))
            with st.container(key='ya_analysis_details'):
                details_tab, comparisons_tab = st.tabs([t('Detalhes e qualidade'), t('Comparações de referência')])
                with details_tab:
                    with st.expander(t('Haplogrupos — cobertura e suporte')):
                        show_lineage_details(result.get('haplogroups',{}),t)
                    with st.expander(t('Valores, qualidade e arquivos de auditoria')):
                        st.caption(t(DISPLAY_NOTE))
                        if result['config'].get('profile','base')!='base':
                            st.caption(t(nomes.profile_detail(result['config']['profile'], result['config']['sources'])))
                        elif any(s['label']==CONE_SUL_NATIVE_LABEL for s in result['config']['sources']):
                            if any(x['label'] in MODERN_IMMIGRANT_POOLS for x in result['config']['sources']):
                                st.caption(t(CONE_SUL_MODERN_NOTE))
                            st.caption(t(CONE_SUL_NOTE))
                        elif is_caribe:
                            st.caption(t(cb.model_note(result['config']['sources'])))
                            if any(s['label'] in MODERN_IMMIGRANT_POOLS for s in result['config']['sources']):
                                st.caption(t(cb.MODERN_NOTE))
                        elif is_tc:
                            st.caption(t(tc.NOTE))
                        else:
                            st.caption(t(JEWISH_PROXY_NOTE))
                        native=result.get('similarity',{}).get('sources',{}).get('Indígenas Americanos',{})
                        if native.get('basis'):
                            st.caption(t('Índice indígena · {v0} SNPs em comum',v0=native.get('common_snps',0)))
                            st.caption(t(AMAZON_INDEX_NOTE if native['basis']=='amazon_published_frequencies' else NATIVE_INDEX_NOTE))
                        for warning in result['warnings']:
                            st.warning(t(warning))
                        st.dataframe(pd.DataFrame([{t('Fonte'): t(r['source']), t('Categoria'): t(r['report_section']), t('Percentual'): round(r['percent'], 4), t('Referências'): r['reference_n']} for r in report_rows(result)]), hide_index=True, width='stretch')
                        st.caption(t('{v0} SNPs usados · {v1} autossomos · otimização convergiu', v0=f"{result['qc']['n_snps']:,}", v1=f"{result['qc']['n_chromosomes']}"))
                        st.caption(t('Cobertura das referências nos SNPs usados'))
                        st.dataframe(pd.DataFrame([{t('Fonte'):t(m['source']),t('Referências selecionadas'):m['selected_individuals'],
                            t('Indivíduos medidos por SNP (mínimo)'):m['called_individuals_min'],
                            t('Indivíduos medidos por SNP (mediana)'):m['called_individuals_median'],
                            t('Indivíduos medidos por SNP (máximo)'):m['called_individuals_max']}
                            for m in result['qc'].get('reference_metrics',[])]),hide_index=True,width='stretch')
                        for m in result['qc'].get('reference_metrics',[]):
                            if m.get('published_frequency_populations'):
                                st.caption(t('Frequências amazônicas complementares')+ f" · {m['published_frequency_matched_fitted_snps']} SNPs")

                        c1, c2 = st.columns(2)
                        c1.download_button(t('Baixar percentuais CSV'), downloads['percentuais.csv'], 'percentuais.csv', 'text/csv')
                        c2.download_button(t('Baixar resultado JSON'), downloads['resultado.json'], 'resultado.json', 'application/json')
                if is_tc or is_caribe:
                    with comparisons_tab:
                        show_regional_similarity(result, t)
                else:
                    with comparisons_tab:
                        if result['config'].get('profile') == pf.PORTUGAL_TRIAL:
                            show_portugal_comparison(panel,raw,filename,result,current,t)
                        with st.expander(t('Índice de semelhança')):
                            show_regional_similarity(result,t)
                        with st.expander(t('Comparar referências bantu')):
                            st.caption(t('Compara Quênia + Moçambique, Quênia somente e Moçambique somente, com os mesmos SNPs. O relatório principal permanece independente dessa comparação.'))
                            st.caption(t('A comparação refaz os três ajustes nos SNPs comuns; o cenário completo pode diferir do relatório principal.'))
                            if result['config'].get('profile') not in pf.TRIALS:
                                st.caption(t('O padrão oriental usa somente 14 referências do Quênia. Moçambique participa apenas dos cenários opcionais desta comparação; o teste mede sensibilidade, não acurácia.'))
                            try:
                                bantu_variants(result['config']['sources'])
                                eligible = True
                            except ValueError:
                                eligible = False
                            if st.button(t('Executar comparação bantu'), disabled=not eligible or current != st.session_state.result_fingerprint):
                                st.session_state.bantu_comparison = None
                                st.session_state.bantu_comparison_fingerprint = None
                                try:
                                    with st.spinner(t('Comparando referências bantu…')):
                                        diagnostic = compare_bantu(panel, raw, result['config'], filename=filename)
                                    st.session_state.bantu_comparison = diagnostic
                                    st.session_state.bantu_comparison_fingerprint = current
                                except (ValueError, RuntimeError) as e:
                                    st.error(t(str(e)))
                            diagnostic = st.session_state.get('bantu_comparison')
                            if diagnostic and st.session_state.get('bantu_comparison_fingerprint') == current == st.session_state.result_fingerprint:
                                table = [{t('Referências orientais'): t(r['variant']),
                                    t('Bantos Ocidentais') + ' (%)': round(r['western_bantu'], 2),
                                    t('Bantos Orientais') + ' (%)': round(r['eastern_bantu'], 2),
                                    t('Total bantu') + ' (%)': round(r['bantu_total'], 2),
                                    t('Total subsaariano') + ' (%)': round(r['ssa_total'], 2),
                                    'SNPs': r['snps']} for r in diagnostic['rows']]
                                st.dataframe(pd.DataFrame(table), hide_index=True, width='stretch')
                                st.download_button(t('Baixar comparação JSON'), json.dumps(diagnostic, ensure_ascii=False, indent=2).encode(),
                                    'comparacao_bantu.json', 'application/json')
                        with st.expander(t('Comparar Senegâmbia')):
                            st.caption(t('Compara as fontes atuais, a retirada de Mandenka, um controle Mende e a coorte completa de 17 Mandenka, nos mesmos SNPs. O controle Mende separa suas referências do Golfo da Guiné quando presentes; os controles são experimentais e não alteram o relatório principal.'))
                            try:
                                senegambia_variants(result['config']['sources'])
                                senegambia_eligible=True
                            except ValueError:
                                senegambia_eligible=False
                            if st.button(t('Executar comparação de Senegâmbia'),disabled=not senegambia_eligible or current!=st.session_state.result_fingerprint):
                                st.session_state.senegambia_comparison=None
                                st.session_state.senegambia_fingerprint=None
                                try:
                                    with st.spinner(t('Comparando referências…')):
                                        diagnostic=compare_senegambia(panel,raw,result['config'],filename=filename)
                                    st.session_state.senegambia_comparison=diagnostic
                                    st.session_state.senegambia_fingerprint=current
                                except (ValueError,RuntimeError) as e:
                                    st.error(t(str(e)))
                            diagnostic=st.session_state.get('senegambia_comparison')
                            if diagnostic and st.session_state.get('senegambia_fingerprint')==current==st.session_state.result_fingerprint:
                                st.dataframe(pd.DataFrame([{t('Cenário'):t(r['variant']),
                                    t('Senegâmbia & Mandingas')+' (%)':r['senegambia'],
                                    t('Golfo da Guiné')+' (%)':r['gulf_of_guinea'],
                                    t('Bantos Ocidentais')+' (%)':r['western_bantu'],
                                    t('Mende — controle experimental')+' (%)':r['mende'],
                                    t('Total subsaariano')+' (%)':r['ssa_total'],'SNPs':r['snps']} for r in diagnostic['rows']]),hide_index=True,width='stretch')
                                st.download_button(t('Baixar comparação JSON'),json.dumps(diagnostic,ensure_ascii=False,indent=2).encode(),'comparacao_senegambia.json','application/json')
                        with st.expander(t('Controlar sinal Ashkenazi')):
                            st.caption(t('Mantém as referências italianas, alemãs, francesas e eslavas escolhidas. Compara os grupos sefarditas e controles sem Ashkenazi ou com a omissão experimental da referência 6, nos mesmos SNPs.'))
                            st.caption(t('O controle mede sensibilidade. Um coeficiente menor não comprova correção; omitir a referência não estima 0% dessa origem.'))
                            try:
                                ashkenazi_variants(result['config']['sources'])
                                ashkenazi_eligible = True
                            except ValueError:
                                ashkenazi_eligible = False
                            if st.button(t('Executar controle Ashkenazi'), disabled=not ashkenazi_eligible or current != st.session_state.result_fingerprint):
                                st.session_state.ashkenazi_control = None
                                st.session_state.ashkenazi_control_fingerprint = None
                                try:
                                    with st.spinner(t('Verificando sinal Ashkenazi…')):
                                        diagnostic = compare_ashkenazi(panel, raw, result['config'], filename=filename)
                                    st.session_state.ashkenazi_control = diagnostic
                                    st.session_state.ashkenazi_control_fingerprint = current
                                except (ValueError, RuntimeError) as e:
                                    st.error(t(str(e)))
                            diagnostic = st.session_state.get('ashkenazi_control')
                            if diagnostic and st.session_state.get('ashkenazi_control_fingerprint') == current == st.session_state.result_fingerprint:
                                st.caption(t('Afinidade Ashkenazi não confirmada. As variações abaixo são sensibilidade às referências, sem probabilidade genealógica ou intervalo de confiança.'))
                                st.dataframe(pd.DataFrame([{t('Cenário'): t(r['variant']),
                                    t('Judeu Ashkenazi')+' (%)': round(r['ashkenazi'], 2) if r['ashkenazi'] is not None else '—',
                                    t(SEPHARDIC_MENA_EUROPE_LABEL)+' (%)': round(r['sephardic'], 2),
                                    t('Total dos proxies judaicos')+' (%)': round(r['jewish_reference_total'], 2),
                                    t('Península Itálica & Mediterrâneo')+' (%)': round(r['italian'], 2) if r['italian'] is not None else '—',
                                    t('Povos Eslavos & Polacos')+' (%)': round(r['slavic'], 2) if r['slavic'] is not None else '—',
                                    t('França')+' (%)': round(r['france'], 2) if r.get('france') is not None else '—',
                                    'SNPs': r['snps']} for r in diagnostic['rows']]), hide_index=True, width='stretch')
                                st.download_button(t('Baixar controle Ashkenazi JSON'), json.dumps(diagnostic, ensure_ascii=False, indent=2).encode(),
                                    'controle_ashkenazi.json', 'application/json')
                                from controle_ashkenazi import ASH_OMISSION_POPULATION
                                if ASH_OMISSION_POPULATION in panel.index:
                                    alternative=deepcopy(result['config'])
                                    next(s for s in alternative['sources'] if s['label']=='Judeu Ashkenazi')['populations']=[ASH_OMISSION_POPULATION]
                                    alternative.update(pf.options_for(result['config'],alternative['sources']))
                                    if alternative['profile'] != pf.REGIONAL_TRIAL:
                                        alternative['profile']='custom'
                                    alternative['version']=VERSION
                                    st.caption(t('A omissão é experimental: a referência retirada não apresentou falha de qualidade estabelecida. O resultado muda com as demais fontes; nenhum percentual é garantido.'))
                                    st.download_button(t('Baixar modelo experimental — Ashkenazi 7'),config_bytes(validate_config(panel,alternative)),
                                        'modelo_ashkenazi_omissao6.json','application/json')
                        with st.expander(t('Comparar referências europeias')):
                            st.caption(t('Compara alemães, eslavos, alternativas da Itália central e controles sem Ashkenazi. Cada comparação usa os mesmos SNPs; o relatório principal permanece independente.'))
                            st.caption(t('O controle alemão separado exige SNPs medidos nos alemães. Toscana e Emília são referências regionais; ampliar uma coorte pode aumentar atribuições cruzadas.'))
                            try:
                                european_variants(result['config']['sources'])
                                european_eligible = True
                            except ValueError:
                                european_eligible = False
                            if st.button(t('Executar comparação europeia'), disabled=not european_eligible or current != st.session_state.result_fingerprint):
                                st.session_state.european_comparison = None
                                st.session_state.european_comparison_fingerprint = None
                                try:
                                    with st.spinner(t('Comparando referências europeias…')):
                                        diagnostic = compare_european(panel, raw, result['config'], filename=filename)
                                    st.session_state.european_comparison = diagnostic
                                    st.session_state.european_comparison_fingerprint = current
                                except (ValueError, RuntimeError) as e:
                                    st.error(t(str(e)))
                            diagnostic = st.session_state.get('european_comparison')
                            if diagnostic and st.session_state.get('european_comparison_fingerprint') == current == st.session_state.result_fingerprint:
                                experiments = [(None, diagnostic['rows'])]
                                if diagnostic.get('german_supported'):
                                    experiments.append(('Somente SNPs medidos nos alemães', diagnostic['german_supported']['rows']))
                                for title, rows in experiments:
                                    if title:
                                        st.caption(t(title))
                                    st.dataframe(pd.DataFrame([{t('Cenário'): t(r['variant']),
                                        t('Península Ibérica')+' (%)': round(r['iberian'], 2) if r['iberian'] is not None else '—',
                                        t('Insular Ibérico')+' (%)': round(r['insular'], 2) if r.get('insular') is not None else '—',
                                        t('Alemanha & Europa Central')+' (%)': round(r['german'], 2),
                                        t('Península Itálica & Mediterrâneo')+' (%)': round(r['italian'], 2),
                                        t('Povos Eslavos & Polacos')+' (%)': round(r['slavic'], 2),
                                        t('França')+' (%)': round(r['france'], 2) if r.get('france') is not None else '—',
                                        t('Judeu Ashkenazi')+' (%)': round(r['ashkenazi'], 2) if r['ashkenazi'] is not None else '—',
                                        'SNPs': r['snps']} for r in rows]), hide_index=True, width='stretch')
                                if diagnostic.get('german_supported_error'):
                                    st.caption(t(diagnostic['german_supported_error']))
                                st.download_button(t('Baixar comparação europeia JSON'), json.dumps(diagnostic, ensure_ascii=False, indent=2).encode(),
                                    'comparacao_europeia.json', 'application/json')
                            if european_eligible:
                                alternative = deepcopy(result['config'])
                                alternative['sources'] = conservative_european_sources(alternative['sources'])
                                alternative.update(pf.options_for(result['config'],alternative['sources']))
                                if alternative['profile'] != pf.REGIONAL_TRIAL:
                                    alternative['profile']='custom'
                                st.caption(t('O modelo para download mantém alemães e eslavos ampliados e restaura as sete referências italianas anteriores. Toscana e Emília ficam nos controles de sensibilidade.'))
                                st.download_button(t('Baixar modelo de revisão europeia'), config_bytes(validate_config(panel, alternative)),
                                    'modelo_revisao_europeia.json', 'application/json')
                        with st.expander(t('Comparar referências judaicas')):
                            if any(s['label']==CONE_SUL_NATIVE_LABEL for s in result['config']['sources']):
                                if any(x['label'] in MODERN_IMMIGRANT_POOLS for x in result['config']['sources']):
                                    st.caption(t(CONE_SUL_MODERN_NOTE))
                                st.caption(t(CONE_SUL_NOTE))
                            elif (result['config'].get('profile') not in pf.TRIALS and
                                  any(s['label']==SEPHARDIC_MENA_EUROPE_LABEL for s in result['config']['sources'])):
                                st.caption(t(JEWISH_PROXY_NOTE))
                            else:
                                st.caption(t('Compara o padrão, referências judaicas mediterrâneas e um controle sem Ashkenazi. Nenhum cenário inclui Druze. Todos usam os mesmos SNPs. A faixa de sensibilidade compara somente cenários com ambas as referências judaicas; omitir Ashkenazi é um controle de ajuste, não evidência de ausência dessa origem.'))
                            try:
                                jewish_variants(result['config']['sources'])
                                jewish_eligible = True
                            except ValueError:
                                jewish_eligible = False
                            if st.button(t('Executar comparação judaica'), disabled=not jewish_eligible or current != st.session_state.result_fingerprint):
                                st.session_state.jewish_comparison = None
                                st.session_state.jewish_comparison_fingerprint = None
                                try:
                                    with st.spinner(t('Comparando referências judaicas…')):
                                        comparison = compare_jewish(panel,raw,result['config'],filename=filename)
                                    st.session_state.jewish_comparison = comparison
                                    st.session_state.jewish_comparison_fingerprint = current
                                except (ValueError,RuntimeError) as e:
                                    st.error(t(str(e)))
                            comparison = st.session_state.get('jewish_comparison')
                            if comparison and st.session_state.get('jewish_comparison_fingerprint') == current == st.session_state.result_fingerprint:
                                st.dataframe(pd.DataFrame([{t('Cenário'):t(r['variant']),
                                    t('Judeu Ashkenazi')+' (%)':('—' if r['ashkenazi'] is None else round(r['ashkenazi'],2)),
                                    t(SEPHARDIC_MENA_EUROPE_LABEL)+' (%)':round(r['sephardic_mizrahi'],2),
                                    t('Total dos proxies judaicos')+' (%)':round(r['jewish_total'],2),
                                    'SNPs':r['snps']}
                                    for r in comparison['rows']]),hide_index=True,width='stretch')
                                shifts=comparison.get('ashkenazi_redistribution',{}).get('shifts',[])
                                if shifts:
                                    st.caption(t('Mudança ao retirar Ashkenazi: indica competição entre referências, sem corrigir automaticamente os percentuais.'))
                                    st.dataframe(pd.DataFrame([{t('Fonte'):t(r['source']),t('Variação (p.p.)'):round(r['percentage_points'],3)} for r in shifts]),hide_index=True,width='stretch')
                                st.download_button(t('Baixar comparação judaica JSON'),json.dumps(comparison,ensure_ascii=False,indent=2).encode(),
                                    'comparacao_judaica.json','application/json')
    with refs_tab:
        with st.container(border=True, key='ya_catalog'):
            st.subheader(t('Referências já salvas'))
            st.write(t('O catálogo contém {v0} populações de {v1} indivíduos. Você envia apenas seu RAW; as referências acompanham o aplicativo.', v0=f'{len(panel.catalog)}', v1=f"{panel.manifest['n_individuals']:,}"))
            filter_col, search_col = st.columns([1,2])
            region = filter_col.selectbox(t('Filtrar categoria'), ['Todas'] + list(SECTIONS), key='catalog_region', format_func=t)
            query = search_col.text_input(t('Pesquisar população'), key='catalog_search')
            frame = pd.DataFrame(panel.catalog)
            if region != 'Todas':
                frame = frame[frame.region == region]
            if query:
                frame = frame[frame.label.str.contains(query, case=False, regex=False) | frame.id.str.contains(query, case=False, regex=False)]
            st.dataframe(frame.assign(label=t(frame.label.map(t)), region=frame.region.map(t)).rename(columns={'label': t('População'), 'id': t('ID do painel'), 'region': t('Categoria'), 'n': t('Amostras')}), hide_index=True, width='stretch')
            if region in ('Todas','Indígena americano'):
                st.subheader(t('Frequências publicadas (complementares)'))
                st.caption(t('Somente para SNPs publicados; não são genótipos individuais.'))
                af=pd.DataFrame([{'População':c['label'],'Amostras':c['n'],'SNPs':c['matched_loci'],'Padrão':c['default_enabled']} for c in panel.published_catalog.values()])
                if query:af=af[af['População'].str.contains(query,case=False,regex=False)]
                st.dataframe(af.rename(columns={k:t(k) for k in af.columns}),hide_index=True,width='stretch')
                st.markdown('[Ribeiro-dos-Santos et al. (2020)](https://doi.org/10.3389/fgene.2020.548507) · CC BY 4.0')
            st.caption(t('Golfo da Guiné inclui Yoruba, Esan, Igbo e Mende. Gana, Togo e Benim aguardam referências genotípicas compatíveis.'))
            st.caption(t('O catálogo agora inclui referências de Angola e Moçambique e 416 canários modernos. Açores e Ghana continuam ausentes; Kongo continua com um indivíduo. Os tamanhos amostrais e a cobertura de SNPs são mostrados nas fontes e nos resultados.'))
    with about_tab:
        with st.container(border=True, key='ya_method'):
            st.subheader(t('Uma comparação exploratória'))
            st.write(t('O aplicativo compara os alelos do RAW com frequências das populações selecionadas e ajusta um HMM diploide por máxima verossimilhança. As proporções são resumidas pela extensão física coberta pelos SNPs aproveitados.'))
            st.write(t('As fontes definem a comparação. Elas não confirmam etnia, religião, país ou origem familiar. Não há validação externa de acurácia nem intervalos de confiança.'))
            st.write(t('O painel usa 28.228 loci autossômicos de base e reúne referências AADR v66, Canárias 2018 e Angola/Moçambique 2019. O número de SNPs compartilhados varia entre estudos. As novas fontes foram harmonizadas por rsID, cromossomo, posição e alelos em build 37.'))
            st.write(t(nomes.WHY[st.session_state.preset] if st.session_state.active_profile=='base'
                       else nomes.profile_detail(st.session_state.active_profile, st.session_state.sources)))
            st.caption(t('Comparar perfis pode alterar os percentuais. Mais referências ou SNPs próximos não garantem maior precisão.'))
            st.caption(t('O RAW e os resultados ficam associados à sua sessão. O código não os envia a serviços de ancestralidade, não registra genótipos em logs e não os adiciona ao repositório. O arquivo ZIP exportado contém o relatório e auditoria, sem o RAW.'))
            st.markdown(th('[Código e instruções](https://github.com/projects-yuri/AutossomalRAWDATA) · [Fonte atribuída ao painel: AADR](https://doi.org/10.7910/DVN/FFIDCW)'))
if __name__ == '__main__':
    app()
