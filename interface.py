"""Visual layer of yAdmixture. Presentation only; no genetics or model logic."""
from html import escape

UI_VERSION = '2.0'

# High contrast hues for white text on the original report's color bands.
BRAND_PURPLE = '#7C3AED'
REPORT_COLORS = {
    'Europeu': '#2563EB',
    'Subsaariano': '#B45309',
    'Indígena americano': '#047857',
    'Ásia Ocidental e Norte da África': '#7C3AED',
    'Ásia Oriental': '#0E7490',
    'Ásia Central e Sul': '#BE185D',
    'Oceania': '#4338CA',
    'Outras referências': '#475569',
}
TRACE_COLOR = '#64748B'

# Interface designed to remain usable with Streamlit's native widgets and focus
# handling. The sidebar palette is set in .streamlit/config.toml.
APP_STYLE = """<style>
:root {
  --ya-violet:#7c3aed; --ya-violet-deep:#6d28d9; --ya-lavender:#ede9fe;
  --ya-text:#172033; --ya-muted:#526078; --ya-bg:#f7f7fb;
  --ya-edge:#e3e5ed; --ya-surface:#ffffff; --ya-sidebar:#151a2e;
}
.stApp {font-variant-numeric:tabular-nums;}
.ya-wordmark,.ya-masthead h1 {
  font-family:Inter,ui-sans-serif,system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
}
[data-testid="stMainBlockContainer"] {
  max-width:1320px; padding:3.65rem 3.25rem 4rem;
}
[data-testid="stHeader"] {background:rgba(247,247,251,.94);}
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
.ya-sidebar-brand {padding:0 0 1.1rem; margin-bottom:.2rem; border-bottom:1px solid #30374d;}
.ya-sidebar-brand .ya-wordmark {color:#c4b5fd; font-size:26px;}
[data-testid="stSidebar"] {border-right:1px solid #252d44;}
[data-testid="stSidebarContent"] {padding-top:.35rem;}
[data-testid="stSidebar"] [data-testid="stFileUploaderDropzone"] {
  border:1px dashed #676483; border-radius:14px; background:#242942;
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
  gap:.35rem; padding:.35rem; background:#eef0f7; border:1px solid #e3e5ed;
  border-radius:13px; width:100%;
}
[data-testid="stMain"] [role="tablist"] [role="tab"] {
  min-height:42px; padding:.52rem .95rem; border-radius:9px; flex:none;
  font-weight:620; color:#536078; white-space:nowrap;
}
[data-testid="stMain"] [role="tablist"] [role="tab"][aria-selected="true"] {
  background:#fff; color:var(--ya-violet-deep); box-shadow:0 1px 5px #18203312;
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
  background:#f5f5fa; border-color:#eaeaf2;
}
.st-key-ya_sources [data-testid="stExpander"] details {
  background:#fafafe; border:1px solid #e6e7ef!important; border-radius:11px;
}
[data-testid="stMain"] [data-testid="stExpander"] details {
  border-color:var(--ya-edge); border-radius:11px;
}
[data-testid="stMain"] [data-testid="stExpander"] summary {padding:.75rem .9rem;}
[data-testid="stMain"] [data-testid="stExpander"] summary:hover {color:var(--ya-violet-deep);}
[data-testid="stMain"] [data-baseweb="input"],
[data-testid="stMain"] [data-baseweb="select"] > div,
[data-testid="stMain"] [data-baseweb="base-input"] {
  border-color:#d9dce8; border-radius:9px; background:#fcfcfe;
}
[data-testid="stMain"] [data-baseweb="input"]:focus-within,
[data-testid="stMain"] [data-baseweb="select"]:focus-within > div {
  border-color:var(--ya-violet); box-shadow:0 0 0 2px #7c3aed20;
}
.stButton button,.stDownloadButton button {
  min-height:42px; border-radius:9px; font-weight:620; transition:background-color .15s, border-color .15s;
}
[data-testid="stMain"] button[kind="primary"] {
  background:var(--ya-violet-deep); color:white; border:1px solid var(--ya-violet-deep);
}
[data-testid="stMain"] button[kind="primary"]:hover:not(:disabled) {background:#5b21b6;border-color:#5b21b6;}
[data-testid="stMain"] button[kind="primary"]:disabled {background:#e9e4f3;color:#756d87;border-color:#e9e4f3;}
.ya-upload-note {
  background:#f2edff; border:1px solid #e0d5fc; color:#4c2f83; padding:1rem 1.1rem;
  border-radius:12px; font-size:.92rem; line-height:1.6;
}
[data-testid="stAlert"] {border-radius:11px;}
.st-key-ya_report_title {margin-top:.7rem;}
[data-testid="stMain"] iframe {border-radius:14px;}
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
