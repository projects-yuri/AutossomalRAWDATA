"""Session-local reference choices, independent from the shared panel."""
from copy import deepcopy
from collections import Counter
import pandas as pd
import streamlit as st
import nomes
import perfis as pf
from i18n import selection_id


WEIGHT_LABELS = {'balanced': 'Automática', 'observed': 'Proporcional à amostra'}


def unique_labels(labels):
    """Streamlit round-trips displayed text. Keep equal-size cohorts distinct."""
    counts = Counter(labels.values())
    return {key: label if counts[label] == 1 else f'{label} · {key}'
            for key, label in labels.items()}


def _weight_id(value):
    return selection_id(value, WEIGHT_LABELS, WEIGHT_LABELS)


def _recover_choice(key, options, default):
    # A tab left open during a deploy may replay a translated label instead of an ID.
    state = st.session_state
    if key in state and state[key] not in options:
        state[key] = default
    return key


def install_options(profile='base',sizes=None,caps=None,weighting='balanced',regional_preset=None):
    state=st.session_state
    state.active_profile=profile
    state.regional_preset=(regional_preset or state.preset) if profile==pf.REGIONAL_TRIAL else None
    state.sample_sizes=dict(sizes or {})
    state.weight_caps=dict(caps or {})
    state.weighting=weighting
    state.plan_epoch=state.get('plan_epoch',0)+1


def selected_n(panel,k):
    return st.session_state.sample_sizes.get(k,panel.catalog_by_id[k]['n'])


def total(panel,s):
    return sum(selected_n(panel,k) for k in s['populations'])


def prune(panel):
    state=st.session_state
    state.weighting = _weight_id(state.get('weighting')) or 'balanced'
    members={k for s in state.sources for k in s['populations']}
    state.sample_sizes={k:n for k,n in state.sample_sizes.items() if k in members}
    keep=set()
    for s in state.sources:
        _,plan=pf.group_plan(panel,s,state.sample_sizes,state.weighting,{},profile=state.active_profile)
        for group in plan:
            key=group['populations'][0]
            if state.weight_caps.get(key,0)<=group['selected']:keep.add(key)
    state.weight_caps={k:n for k,n in state.weight_caps.items() if k in keep}


def custom():
    # An edited regional panel keeps the parent model and ranking rules.
    if st.session_state.active_profile != pf.REGIONAL_TRIAL:
        st.session_state.active_profile='custom'


def reset_weights():
    state=st.session_state
    state.weight_caps={}
    state.weighting='balanced'
    state.plan_epoch+=1


def profile_description(panel,t):
    state=st.session_state
    profile=state.active_profile
    if profile=='base':
        st.caption(t(nomes.WHY[state.preset]))
    else:
        st.caption(t(nomes.profile_detail(profile, state.sources)))
    if profile == pf.REGIONAL_TRIAL:
        st.caption(t(nomes.REGIONAL_LIMIT))
        if any(s['label']==pf.ITALIAN_LABEL for s in state.sources):
            st.caption(t(nomes.REGIONAL_MIGRANTS))
    elif profile == pf.PORTUGAL_TRIAL:
        st.caption(t(nomes.TRIAL_LIMIT))
    elif profile!='base' and profile!='custom':
        st.caption(t('Comparar perfis pode alterar os percentuais. Mais referências ou SNPs próximos não garantem maior precisão.'))
    relevant=(*pf_labels(),pf.ITALIAN_LABEL)
    summary=[f"{t(s['label'])} · {total(panel,s)}" for s in state.sources if s['label'] in relevant]
    if summary:
        st.caption('　|　'.join(summary))
    if profile not in pf.TRIALS and any(s['label'] == 'Península Ibérica' and pf.PORTUGAL in s['populations'] for s in state.sources):
        st.caption(t(nomes.PORTUGAL_NOTE))


def pf_labels():
    from ancestralidade import INSULAR_LABELS,PENINSULAR_LABELS
    return (*INSULAR_LABELS,*PENINSULAR_LABELS)


def balance_editor(panel,t):
    state=st.session_state
    sources=state.sources
    if not sources:return
    regional=state.active_profile == pf.REGIONAL_TRIAL
    epoch=str(state.editor_epoch)+'_'+str(state.plan_epoch)
    if regional:
        st.info(t(nomes.REGIONAL_BALANCE))
    elif state.active_profile in pf.TRIALS:
        st.caption(t(nomes.TRIAL_BALANCE))
    else:
        st.caption(t('O peso automático limita a influência das populações maiores dentro da fonte. Com 9, 4 e 5 pessoas, os pesos são 4, 4 e 4. Quem tem só uma pessoa continua com peso 1.'))
    left,right=st.columns(2)
    modes=list(WEIGHT_LABELS)
    mode_key='balance_mode_'+epoch
    previous = _weight_id(state.get('weighting')) or 'balanced'
    _recover_choice(mode_key, modes, _weight_id(state.get(mode_key)) or previous)
    selected=left.selectbox(t('Distribuição por população'),modes,index=modes.index(previous),
        format_func=lambda k:t(WEIGHT_LABELS[k]),key=mode_key)
    mode=state.weighting=_weight_id(selected) or previous
    labels=[t(s['label']) for s in sources]
    index=right.selectbox(t('Fonte para ajustar'),list(range(len(sources))),
                          format_func=lambda i:labels[i],key=_recover_choice('balance_source_'+epoch,range(len(sources)),0))
    source=sources[index]
    if not source['populations']:return
    def label(k):
        return t(panel.catalog_by_id[k]['label'])
    def group_label(g):
        if g['group']=='Turquia e Bálcãs':
            return t(g['group']) if len(g['populations'])>1 else label(g['populations'][0])
        if regional and g['group']==pf.MAGHREB_JEWISH[0]:
            return t('Sefardita do Norte da África')
        return label(g['group']) if g['group'] in panel.catalog_by_id else label(g['populations'][0])
    _,plan=pf.group_plan(panel,source,state.sample_sizes,mode,state.weight_caps,profile=state.active_profile)
    table=[{t('População'):group_label(g),
            t('Pessoas disponíveis'):sum(panel.catalog_by_id[k]['n'] for k in g['populations']),
            t('Pessoas selecionadas'):g['selected'],t('Peso automático'):g['automatic'],
            t('Peso no grupo'):g['weight']} for g in plan]
    st.dataframe(pd.DataFrame(table),hide_index=True,width='stretch')
    if regional and any(g['group']==pf.MAGHREB_JEWISH[0] for g in plan):
        st.caption(t(nomes.REGIONAL_WEIGHT))
    st.caption(t('Os recortes usam pessoas reais. O peso ajusta a contribuição da população na frequência de alelos. Os percentuais continuam livres.'))
    key=epoch+'_'+str(index)
    pops=source['populations']
    def member_label(k):
        if regional:
            if k in pf.MAGHREB_JEWISH:
                return t('Sefardita do Norte da África')+' · '+k
            if k in pf.EAST_SEPHARDIC:
                return t('Sefardita ibérico')+' · '+k
        return label(k)+' · '+k
    k=st.selectbox(t('População para ajustar'),pops,format_func=member_label,
                   key=_recover_choice('balance_pop_'+key,pops,pops[0]))
    group=next(g for g in plan if k in g['populations'])
    cap_key=group['populations'][0]
    if len(group['populations'])>1:
        st.caption(t('Soma das coortes da mesma população')+' · '+group_label(group))
    left,right=st.columns(2)
    available=panel.catalog_by_id[k]['n']
    choices=sorted([*panel.size_options.get(k,{}),available],reverse=True)
    size=left.selectbox(t('Pessoas selecionadas'),choices,index=choices.index(selected_n(panel,k)),
                        key=_recover_choice('size_'+key+'_'+k,choices,selected_n(panel,k)),disabled=len(choices)==1)
    selected_before=selected_n(panel,k)
    if size!=selected_before:
        if size==available:state.sample_sizes.pop(k,None)
        else:state.sample_sizes[k]=size
        if (not regional or
                state.weight_caps.get(cap_key,0) > group['selected'] - selected_before + size):
            state.weight_caps.pop(cap_key,None)
        custom()
        st.rerun()
    if len(choices)==1:left.caption(t('Esta população só está disponível no tamanho indicado.'))
    values=[0,*range(1,group['selected']+1)]
    cap=right.selectbox(t('Peso no grupo'),values,index=state.weight_caps.get(cap_key,0),
        format_func=lambda n:str(n) if n else t('Automática')+' · '+str(group['automatic']),
        key=_recover_choice('cap_'+key+'_'+cap_key+'_'+str(group['selected'])+'_'+mode,
                            values,state.weight_caps.get(cap_key,0)))
    if cap!=state.weight_caps.get(cap_key,0):
        if cap:state.weight_caps[cap_key]=cap
        else:state.weight_caps.pop(cap_key,None)
        st.rerun()
    st.button(t('Restaurar balanceamento'),on_click=reset_weights,key='balance_restore')
