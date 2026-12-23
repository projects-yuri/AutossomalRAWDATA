"""Visual layer of yAdmixture. Presentation only; no genetics or model logic."""
from html import escape

UI_VERSION = '2.2.2'

# High contrast hues for white text on the original report's color bands.
BRAND_PURPLE = '#7C3AED'
DARK_REPORT = dict(background='#17171F',canvas='#0B0B10',ink='#F1F0F7',muted='#B0ADBF',edge='#31313F',brand='#C4B5FD')
SIMILARITY_COLORS = {'high':'#82B6F9','mid':'#F3D78C','low':'#F3A0AA','neutral':'#B0ADBF'}
REPORT_COLORS = {
    'Europeu': '#2563EB',
    'Subsaariano': '#B45309',
    'Indígena americano': '#047857',
    'Ásia Ocidental e Norte da África': '#7C3AED',
    'Ásia Oriental': '#0E7490',
    'Ásia Central e Sul': '#BE185D',
    'Oceania': '#4338CA',
    'Turquia e Cáucaso': '#6333B5',
    'Regiões vizinhas': '#0B7165',
    'Diáspora judaica': '#8B366A',
    'Outras referências': '#475569',
}
TRACE_COLOR = '#64748B'

# Interface designed to remain usable with Streamlit's native widgets and focus
# handling. The sidebar palette is set in .streamlit/config.toml.
APP_STYLE = """<style>
/* Streamlit sets the app and sidebar color-scheme when the viewer changes
   its native theme. light-dark() follows that setting, not the OS alone. */
.stApp {
  --ya-violet:light-dark(#7c3aed,#a78bfa);
  --ya-violet-deep:light-dark(#6d28d9,#c4b5fd);
  --ya-text:light-dark(#172033,#f1f0f7);
  --ya-muted:light-dark(#526078,#b0adbf);
  --ya-bg:light-dark(#f7f7fb,#0b0b10);
  --ya-edge:light-dark(#e3e5ed,#31313f);
  --ya-surface:light-dark(#ffffff,#17171f);
  --ya-sidebar:#151a2e;
  --ya-tabs:light-dark(#eef0f7,#111119);
  --ya-input:light-dark(#fcfcfe,#1b1b26);
  --ya-subtle:light-dark(#fafafe,#1b1b26);
  font-variant-numeric:tabular-nums;
}
.ya-wordmark,.ya-masthead h1 {
  font-family:Inter,ui-sans-serif,system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
}
[data-testid="stMainBlockContainer"] {
  max-width:1320px; padding:3.65rem 3.25rem 4rem;
}
[data-testid="stHeader"] {background:var(--ya-bg);}
[data-testid="stMain"] h1,[data-testid="stMain"] h2,[data-testid="stMain"] h3 {
  letter-spacing:-.035em; font-weight:680;
}
[data-testid="stMain"] h2 {font-size:1.27rem; line-height:1.35;}
[data-testid="stMain"] h3 {font-size:1.03rem; line-height:1.4;}
.ya-masthead {padding:0 0 .95rem;}
.ya-wordmark {
  display:inline-block; color:var(--ya-violet-deep); font-weight:800;
  font-size:30px; line-height:1.15; letter-spacing:-1.5px;
}
.ya-masthead h1 {
  font-size:clamp(1.55rem,3vw,2.2rem); line-height:1.17;
  margin:.38rem 0 0; padding:0; color:var(--ya-text);
}
.ya-sidebar-brand {padding:0 0 1.1rem; margin-bottom:.2rem; border-bottom:1px solid #353545;}
.ya-sidebar-brand .ya-wordmark {color:#c4b5fd; font-size:26px;}
[data-testid="stSidebar"] {border-right:1px solid #353545;}
[data-testid="stSidebarContent"] {padding-top:.35rem;}
[data-testid="stSidebar"] [data-testid="stFileUploaderDropzone"] {
  border:1px dashed #676483; border-radius:14px; background:color-mix(in srgb,currentColor 7%,transparent);
  padding:.8rem .8rem;
}
[data-testid="stSidebar"] [data-testid="stFileUploaderDropzone"]:hover {
  border-color:#c4b5fd;
}
[data-testid="stSidebar"] [data-testid="stFileUploaderDropzone"] small {
  font-size:.72rem;
}
[data-testid="stSidebar"] [data-testid="stWidgetLabel"] p {
  font-weight:600; font-size:.83rem;
}
[data-testid="stSidebar"] h2,[data-testid="stSidebar"] h3 {
  letter-spacing:-.02em; font-size:1.05rem; font-weight:650;
}
[data-testid="stMain"] [data-testid="stWidgetLabel"] p {font-weight:600;color:var(--ya-text);}
[data-testid="stMain"] [data-testid="stCaptionContainer"],
[data-testid="stMain"] [data-testid="stCaptionContainer"] p,
[data-testid="stMain"] [data-testid="stCaptionContainer"] span {color:var(--ya-muted)!important;opacity:1!important;}
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] p,
[data-testid="stSidebar"] [data-testid="stCaptionContainer"] span {color:#b3bed3!important;opacity:1!important;}
[data-testid="stMain"] [data-testid="stTabs"] [role="tablist"] {
  gap:.35rem; padding:.35rem; background:var(--ya-tabs); border:1px solid var(--ya-edge);
  border-radius:13px; width:100%;
}
[data-testid="stMain"] [role="tablist"] [role="tab"] {
  min-height:42px; padding:.52rem .95rem; border-radius:9px; flex:none;
  font-weight:620; color:var(--ya-muted); white-space:nowrap;
}
[data-testid="stMain"] [role="tablist"] [role="tab"][aria-selected="true"] {
  background:var(--ya-surface); color:var(--ya-violet-deep); box-shadow:0 1px 5px #18203312;
}
[data-testid="stMain"] [role="tablist"] [role="tab"]:focus-visible {
  outline:2px solid var(--ya-violet); outline-offset:1px;
}
[data-testid="stMain"] [data-baseweb="tab-highlight"],
[data-testid="stMain"] [data-baseweb="tab-border"],
[data-testid="stMain"] [data-testid="stTabHighlight"],
[data-testid="stMain"] [data-testid="stTabBorder"] {display:none;}
[data-testid="stMain"] [role="tabpanel"] {padding-top:1rem;}
[data-testid="stMain"] [data-testid="stVerticalBlockBorderWrapper"] {
  border-radius:16px!important; border-color:var(--ya-edge)!important;
}
.st-key-ya_setup,.st-key-ya_sources,.st-key-ya_run,.st-key-ya_catalog,.st-key-ya_method {
  background:var(--ya-surface); border:1px solid var(--ya-edge)!important;
  border-radius:18px!important; padding:1.25rem 1.35rem!important;
  box-shadow:0 3px 14px rgba(28,32,56,.035);
}
.st-key-ya_run {border-top:3px solid var(--ya-violet)!important;}
.st-key-ya_sources [data-testid="stTabs"] [role="tablist"],
.st-key-ya_analysis_details [data-testid="stTabs"] [role="tablist"] {
  background:var(--ya-tabs); border-color:var(--ya-edge);
}
.st-key-ya_sources [data-testid="stExpander"] details {
  background:var(--ya-subtle); border:1px solid var(--ya-edge)!important; border-radius:11px;
}
[data-testid="stMain"] [data-testid="stExpander"] details {
  border-color:var(--ya-edge); border-radius:11px;
}
[data-testid="stMain"] [data-testid="stExpander"] summary {padding:.75rem .9rem;}
[data-testid="stMain"] [data-testid="stExpander"] summary:hover {color:var(--ya-violet-deep);}
[data-testid="stMain"] [data-baseweb="input"],
[data-testid="stMain"] [data-baseweb="select"] > div,
[data-testid="stMain"] [data-baseweb="base-input"] {
  border-color:var(--ya-edge); border-radius:9px; background:var(--ya-input);
}
[data-testid="stMain"] [data-baseweb="input"]:focus-within,
[data-testid="stMain"] [data-baseweb="select"]:focus-within > div {
  border-color:var(--ya-violet); box-shadow:0 0 0 2px #7c3aed20;
}
.stButton button,.stDownloadButton button {
  min-height:42px; border-radius:9px; font-weight:620; transition:background-color .15s, border-color .15s;
}
[data-testid="stMain"] button[kind="primary"] {
  background:light-dark(#6d28d9,#a78bfa); color:light-dark(#ffffff,#170d2e); border:1px solid var(--ya-violet);
}
[data-testid="stMain"] button[kind="primary"]:hover:not(:disabled) {background:light-dark(#5b21b6,#c4b5fd);border-color:var(--ya-violet);}
[data-testid="stMain"] button[kind="primary"]:disabled {background:light-dark(#e9e4f3,#282431);color:light-dark(#756d87,#9a94a9);border-color:var(--ya-edge);}
.ya-upload-note {
  background:light-dark(#f2edff,#201831); border:1px solid light-dark(#e0d5fc,#44335f); color:light-dark(#4c2f83,#ded1ff); padding:1rem 1.1rem;
  border-radius:12px; font-size:.92rem; line-height:1.6;
}
[data-testid="stAlert"] {border-radius:11px;}
.st-key-ya_report_title {margin-top:.7rem;}
/* Scoped to the on-screen report, not the exported HTML. */
[data-testid="stMain"] .aa-report.aa-live {
  background:var(--ya-surface);color:var(--ya-text);border-color:var(--ya-edge);
  --aa-muted:var(--ya-muted);
  --aa-high:light-dark(#1D4ED8,#82B6F9);
  --aa-mid:light-dark(#846008,#F3D78C);
  --aa-low:light-dark(#A82C43,#F3A0AA);
  --aa-neutral:var(--ya-muted);
}
[data-testid="stMain"] .aa-live .aa-head p,
[data-testid="stMain"] .aa-live .aa-row small {color:var(--ya-muted);}
[data-testid="stMain"] .aa-live .aa-head .aa-haplogroups,
[data-testid="stMain"] .aa-live .aa-foot strong {color:var(--ya-text);}
[data-testid="stMain"] .aa-live .aa-brand-y,
[data-testid="stMain"] .aa-live .aa-brand-word {color:var(--ya-violet-deep);}
[data-testid="stMain"] .aa-live .aa-row {border-color:var(--ya-edge);}
[data-testid="stMain"] .aa-live .aa-foot {background:var(--ya-tabs);color:var(--ya-muted);}
[data-testid="stMain"] .aa-live .aa-notice {
  background:light-dark(#fff2d9,#302217);color:light-dark(#685120,#f8dca3);
}
[data-testid="stMain"] .aa-live .aa-row i {
  outline:1px solid light-dark(transparent,#ffffff40);
}
[data-testid="stMain"] [data-testid="stDataFrame"] {border-radius:11px;}
@media(max-width:900px) {
  [data-testid="stMainBlockContainer"] {padding:3.65rem 1.8rem 3rem;}
  .st-key-ya_setup,.st-key-ya_sources,.st-key-ya_run,.st-key-ya_catalog,.st-key-ya_method {
    padding:1rem!important;
  }
}
@media(max-width:640px) {
  [data-testid="stMainBlockContainer"] {padding:3.7rem .9rem 2.5rem;}
  .ya-wordmark {font-size:26px;}
  .ya-masthead h1 {font-size:1.55rem;}
  .ya-masthead {padding-bottom:.3rem;}
  [data-testid="stMain"] [role="tablist"] [role="tab"] {padding:.48rem .7rem;font-size:.84rem;}
  .st-key-ya_setup [data-testid="stHorizontalBlock"],
  .st-key-ya_sources [data-testid="stHorizontalBlock"],
  .st-key-ya_run [data-testid="stHorizontalBlock"],
  .st-key-ya_catalog [data-testid="stHorizontalBlock"] {
    flex-wrap:wrap;
  }
  .st-key-ya_setup [data-testid="stColumn"],
  .st-key-ya_sources [data-testid="stColumn"],
  .st-key-ya_run [data-testid="stColumn"],
  .st-key-ya_catalog [data-testid="stColumn"] {flex:1 1 100%!important; min-width:0!important;}
}
@media(prefers-reduced-motion:reduce) {.stButton button,.stDownloadButton button {transition:none;}}
</style>"""


def brand_header(title):
    return '<header class="ya-masthead"><div class="ya-wordmark">yAdmixture</div><h1>'+escape(title)+'</h1></header>'


def sidebar_brand():
    return '<div class="ya-sidebar-brand"><span class="ya-wordmark">yAdmixture</span></div>'


def upload_note(text):
    return '<div class="ya-upload-note" role="status">'+escape(text)+'</div>'
