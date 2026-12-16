"""Local translations. Canonical model/population IDs never depend on language."""
import re
from html.parser import HTMLParser

LANGUAGES={'pt':'Português','en':'English','es':'Español'}
# Portuguese | English | Spanish. No network service is used for translation.
_DATA='''
Ancestralidade Aberta|Open Ancestry|Ascendencia Abierta
ANCESTRALIDADE ABERTA|OPEN ANCESTRY|ASCENDENCIA ABIERTA
Seu DNA, suas referências|Your DNA, your references|Tu ADN, tus referencias
Explore sua composição autossômica com modelos prontos ou escolha as populações que fazem sentido para a sua investigação.|Explore your autosomal composition using presets or select reference populations for your investigation.|Explora tu composición autosómica con modelos predefinidos o elige poblaciones de referencia para tu investigación.
Seu arquivo de DNA|Your DNA file|Tu archivo de ADN
Enviar RAW|Upload RAW|Subir RAW
Carregar demonstração|Load demonstration|Cargar demostración
Dados para analisar|Data to analyze|Datos para analizar
Meu RAW|My RAW|Mi RAW
Demonstração|Demonstration|Demostración
Versão do genoma|Genome build|Versión del genoma
Limpar esta análise|Clear this analysis|Borrar este análisis
Nome no relatório|Report name|Nombre del informe
Minha análise|My analysis|Mi análisis
Demonstração simulada|Simulated demonstration|Demostración simulada
Analisar DNA|Analyze DNA|Analizar ADN
Populações de referência|Reference populations|Poblaciones de referencia
Como funciona|How it works|Cómo funciona
1. Escolha o modelo|1. Choose a model|1. Elige el modelo
Modelo pronto|Preset model|Modelo predefinido
Carregar modelo|Load model|Cargar modelo
Carregar substitui as fontes abaixo. Você pode editá-las antes de analisar.|Loading replaces the sources below. You can edit them before analyzing.|Cargar reemplaza las fuentes siguientes. Puedes editarlas antes del análisis.
2. Revise as fontes|2. Review the sources|2. Revisa las fuentes
＋ Adicionar fonte|＋ Add source|＋ Añadir fuente
Escolher uma população conhecida · opcional|Choose a known population · optional|Elegir una población conocida · opcional
Se você conhece uma origem familiar, pode escolher uma referência correspondente. Isso muda as fontes da comparação, sem fixar percentuais.|If you know a family origin, you can choose a corresponding reference. This changes the comparison sources without fixing percentages.|Si conoces un origen familiar, puedes elegir una referencia correspondiente. Esto cambia las fuentes sin fijar porcentajes.
População conhecida|Known population|Población conocida
Como usar|How to use|Cómo usar
Substituir uma fonte|Replace a source|Reemplazar una fuente
Adicionar fonte separada|Add a separate source|Añadir una fuente separada
Fonte para substituir|Source to replace|Fuente a reemplazar
Usada apenas quando a ação for substituir uma fonte.|Only used when replacing a source.|Solo se usa al reemplazar una fuente.
Aplicar população|Apply population|Aplicar población
Nome da fonte|Source name|Nombre de la fuente
Categoria do relatório|Report category|Categoría del informe
Populações desta fonte|Populations in this source|Poblaciones de esta fuente
Digite para buscar. Várias populações selecionadas serão agrupadas em uma única fonte.|Type to search. Selected populations are pooled into one source.|Escribe para buscar. Las poblaciones seleccionadas se agrupan en una fuente.
Remover fonte|Remove source|Eliminar fuente
Guardar ou importar um modelo|Save or import a model|Guardar o importar un modelo
O JSON contém apenas a escolha de fontes e os parâmetros, sem genótipos.|The JSON contains only sources and settings, without genotypes.|El JSON solo contiene fuentes y parámetros, sin genotipos.
Importar modelo JSON|Import model JSON|Importar modelo JSON
Aplicar modelo importado|Apply imported model|Aplicar modelo importado
Baixar meu modelo JSON|Download my model JSON|Descargar mi modelo JSON
Parâmetros avançados|Advanced settings|Parámetros avanzados
O espaçamento reduz redundância entre SNPs. A transição controla a suavização; não data sua mistura.|Spacing reduces SNP redundancy. Transition controls smoothing; it does not date admixture.|El espaciado reduce la redundancia entre SNPs. La transición controla el suavizado; no fecha la mezcla.
Espaçamento (cM)|Spacing (cM)|Espaciado (cM)
Transição do HMM|HMM transition|Transición del HMM
Cobertura mínima|Minimum coverage|Cobertura mínima
3. Gere seu relatório|3. Generate your report|3. Genera tu informe
Preparando análise…|Preparing analysis…|Preparando análisis…
Análise concluída|Analysis completed|Análisis completado
Não foi possível concluir|Unable to complete|No se pudo completar
Erro ao analisar|Analysis error|Error de análisis
Seu relatório|Your report|Tu informe
Baixar imagem PNG|Download PNG image|Descargar imagen PNG
Baixar relatório HTML|Download HTML report|Descargar informe HTML
Baixar todos os arquivos|Download all files|Descargar todos los archivos
Valores, qualidade e arquivos de auditoria|Values, quality and audit files|Valores, calidad y archivos de auditoría
Baixar percentuais CSV|Download percentages CSV|Descargar porcentajes CSV
Baixar resultado JSON|Download result JSON|Descargar resultado JSON
Referências já salvas|Included references|Referencias incluidas
Filtrar categoria|Filter category|Filtrar categoría
Pesquisar população|Search populations|Buscar poblaciones
Todas|All|Todas
Uma comparação exploratória|An exploratory comparison|Una comparación exploratoria
O arquivo é processado no servidor durante esta sessão. Não é gravado no GitHub nem incluído nos downloads de resultado.|The file is processed on the server during this session. It is not stored in GitHub or included in result downloads.|El archivo se procesa en el servidor durante esta sesión. No se guarda en GitHub ni se incluye en las descargas.
Envie seu RAW na barra lateral ou carregue a demonstração para experimentar.|Upload your RAW in the sidebar or load the demonstration to try it.|Sube tu RAW en la barra lateral o carga la demostración para probarlo.
Demonstração com genótipos simulados. Os valores não pertencem a uma pessoa.|Demonstration using simulated genotypes. These values do not belong to a person.|Demostración con genotipos simulados. Los valores no pertenecen a una persona.
Este painel usa build 37. Converta o RAW de build 38 antes de analisar.|This panel uses build 37. Convert build 38 RAW coordinates before analyzing.|Este panel usa build 37. Convierte las coordenadas del RAW build 38 antes de analizar.
Resultado de demonstração com genótipos simulados.|Demonstration result using simulated genotypes.|Resultado de demostración con genotipos simulados.
Os dados ou o modelo mudaram. Este relatório é da análise anterior; clique em Analisar DNA para atualizar.|The data or model changed. This report belongs to the previous analysis; click Analyze DNA to update.|Los datos o el modelo cambiaron. Este informe corresponde al análisis anterior; pulsa Analizar ADN para actualizar.
O cálculo encontrou um erro inesperado. Revise o formato do RAW e tente com menos fontes.|The calculation encountered an unexpected error. Check the RAW format and try fewer sources.|El cálculo encontró un error inesperado. Revisa el formato del RAW y prueba con menos fuentes.
O modelo JSON deve ter até 1 MB.|The model JSON must be at most 1 MB.|El modelo JSON debe tener como máximo 1 MB.
Modelo inválido: {v0}|Invalid model: {v0}|Modelo inválido: {v0}
Modelo exploratório independente|Independent exploratory model|Modelo exploratorio independiente
v{v0} · Modelo exploratório independente|v{v0} · Independent exploratory model|v{v0} · Modelo exploratorio independiente
{v0} populações · {v1} SNPs disponíveis|{v0} populations · {v1} available SNPs|{v0} poblaciones · {v1} SNPs disponibles
Arquivo carregado: {v0} · {v1} MB|Uploaded file: {v0} · {v1} MB|Archivo cargado: {v0} · {v1} MB
{v0} populações · {v1} referências|{v0} populations · {v1} references|{v0} poblaciones · {v1} referencias
{v0} SNPs usados · {v1} autossomos · otimização convergiu|{v0} SNPs used · {v1} autosomes · optimizer converged|{v0} SNPs usados · {v1} autosomas · optimización convergente
O catálogo contém {v0} populações de {v1} indivíduos. Você envia apenas seu RAW; as referências acompanham o aplicativo.|The catalog contains {v0} populations from {v1} individuals. You only upload your RAW; references are included.|El catálogo contiene {v0} poblaciones de {v1} individuos. Solo subes tu RAW; las referencias están incluidas.
Europeu|European|Europeo
Subsaariano|Sub-Saharan African|Africano subsahariano
Indígena americano|Indigenous American|Indígena americano
Ásia Ocidental e Norte da África|West Asian and North African|Asia Occidental y Norte de África
Ásia Oriental|East Asian|Asia Oriental
Ásia Central e Sul|Central and South Asian|Asia Central y del Sur
Oceania|Oceania|Oceanía
Outras referências|Other references|Otras referencias
América Latina|Latin America|América Latina
Norte da África|North African|Norte de África
Oriente Médio — experimental|Middle Eastern — experimental|Oriente Medio — experimental
Ibérico|Iberian|Ibérico
Mediterrâneo europeu|Mediterranean European|Europeo mediterráneo
Broadly Northern European — proxy|Broadly Northern European — proxy|Europeo del norte amplio — proxy
África ocidental|West African|África occidental
Bantu — Malawi e África austral|Bantu — Malawi and southern Africa|Bantú — Malawi y África austral
Bantu — África oriental|Bantu — East Africa|Bantú — África oriental
Florestas centro-africanas|Central African forest references|Referencias forestales centroafricanas
Norte da África — Marrocos|North African — Morocco|Norte de África — Marruecos
Judeu sefardita — proxy judaico amplo|Sephardic Jewish — broad Jewish proxy|Judío sefardí — proxy judío amplio
Marrocos|Morocco|Marruecos
Mozabita|Mozabite|Mozabita
Saaraui|Saharawi|Saharaui
Egípcio|Egyptian|Egipcio
Árabe peninsular — proxy beduíno|Peninsular Arab — Bedouin proxy|Árabe peninsular — proxy beduino
Levantino|Levantine|Levantino
Iraniano|Iranian|Iraní
Cáucaso|Caucasus|Cáucaso
Anatólia|Anatolian|Anatolia
Fonte|Source|Fuente
Categoria|Category|Categoría
Percentual|Percentage|Porcentaje
Referências|References|Referencias
População|Population|Población
ID do painel|Panel ID|ID del panel
Amostras|Samples|Muestras
Galician (Galícia)|Galician (Galicia)|Galician (Galicia)
Andalusian (Andaluzia)|Andalusian (Andalusia)|Andalusian (Andalucía)
Judeus da Turquia — referência sefardita aproximada|Turkish Jews — approximate Sephardic reference|Judíos de Turquía — referencia sefardí aproximada
Bantu da África austral|Southern African Bantu|Bantú de África austral
Bantu do Quênia|Kenyan Bantu|Bantú de Kenia
GRCh37 / build 37|GRCh37 / build 37|GRCh37 / build 37
GRCh38 / build 38 — converter antes|GRCh38 / build 38 — convert first|GRCh38 / build 38 — convertir antes
Ancestry, 23andMe ou MyHeritage, até 40 MB. ZIP: um único RAW.|Ancestry, 23andMe or MyHeritage, up to 40 MB. ZIP: a single RAW.|Ancestry, 23andMe o MyHeritage, hasta 40 MB. ZIP: un solo RAW.
As posições do RAW precisam estar em build 37; este aplicativo não converte coordenadas.|RAW positions must use build 37; this app does not convert coordinates.|Las posiciones del RAW deben usar build 37; esta aplicación no convierte coordenadas.
O grupo judaico amplo é uma aproximação heterogênea, não uma referência sefardita validada. O painel não contém judeus libaneses nem amostras diretas alemãs/inglesas; a fonte europeia ampla usa Orcadian, French Brittany e Norwegian.|The broad Jewish pool is a heterogeneous proxy, not a validated Sephardic reference. The panel has no Lebanese Jewish or direct German/English samples; the broad European source uses Orcadian, French Brittany and Norwegian.|El grupo judío amplio es un proxy heterogéneo, no una referencia sefardí validada. El panel no contiene judíos libaneses ni muestras directas alemanas/inglesas; la fuente europea amplia usa Orcadian, French Brittany y Norwegian.
O aplicativo compara os alelos do RAW com frequências das populações selecionadas e ajusta um HMM diploide por máxima verossimilhança. As proporções são resumidas pela extensão física coberta pelos SNPs aproveitados.|The app compares RAW alleles with selected population frequencies and fits a diploid HMM by maximum likelihood. Proportions summarize the physical length covered by retained SNPs.|La aplicación compara alelos del RAW con frecuencias de las poblaciones elegidas y ajusta un HMM diploide por máxima verosimilitud. Las proporciones resumen la extensión física cubierta por los SNPs retenidos.
As fontes definem a comparação. Elas não confirmam etnia, religião, país ou origem familiar. Não há validação externa de acurácia nem intervalos de confiança.|Sources define the comparison. They do not confirm ethnicity, religion, country or family origins. There is no external accuracy validation or confidence interval.|Las fuentes definen la comparación. No confirman etnia, religión, país u origen familiar. No hay validación externa de precisión ni intervalos de confianza.
O painel é um subconjunto HO atribuído ao AADR v66, com 28.228 marcadores autossômicos antes dos filtros. Build 37 e unidade do mapa foram herdados dos metadados da análise anterior.|The panel is an HO subset attributed to AADR v66, with 28,228 autosomal markers before filtering. Build 37 and map units were inherited from previous metadata.|El panel es un subconjunto HO atribuido a AADR v66, con 28.228 marcadores autosómicos antes de los filtros. Build 37 y las unidades del mapa proceden de los metadatos anteriores.
Não há portugueses modernos, Açores, Madeira, Romani ou referências regionais adequadas de Angola/Congo neste catálogo. As populações disponíveis são aproximações específicas, com tamanhos amostrais visíveis.|This catalog has no modern Portuguese, Azorean, Madeiran, Romani or adequate regional Angola/Congo references. Available populations are specific proxies with visible sample sizes.|Este catálogo no contiene portugueses modernos, Azores, Madeira, romaníes ni referencias regionales adecuadas de Angola/Congo. Las poblaciones disponibles son aproximaciones con tamaños de muestra visibles.
O RAW e os resultados ficam associados à sua sessão. O código não os envia a serviços de ancestralidade, não registra genótipos em logs e não os adiciona ao repositório. O arquivo ZIP exportado contém o relatório e auditoria, sem o RAW.|RAW data and results belong to your session. The code does not send them to ancestry services, log genotypes or add them to the repository. The exported ZIP contains the report and audit files, without the RAW.|El RAW y los resultados pertenecen a tu sesión. El código no los envía a servicios de ascendencia, no registra genotipos ni los añade al repositorio. El ZIP exportado contiene el informe y la auditoría, sin el RAW.
Qualidade do ajuste|Fit quality|Calidad del ajuste
Ancestralidade Aberta · modelo exploratório|Open Ancestry · exploratory model|Ascendencia Abierta · modelo exploratorio
Composição estimada com as referências selecionadas|Composition estimated using selected references|Composición estimada con las referencias seleccionadas
{v0} SNPs · {v1} autossomos · HMM diploide|{v0} SNPs · {v1} autosomes · diploid HMM|{v0} SNPs · {v1} autosomas · HMM diploide
{v0} SNPs · {v1} autossomos · referências selecionadas|{v0} SNPs · {v1} autosomes · selected references|{v0} SNPs · {v1} autosomas · referencias seleccionadas
As proporções dependem do painel e do modelo selecionado.|Proportions depend on the panel and selected model.|Las proporciones dependen del panel y del modelo seleccionado.
Pesos exploratórios condicionais às fontes escolhidas. Não identificam etnia, religião ou origem familiar. Sem validação externa ou intervalos de confiança.|Exploratory weights conditional on the selected sources. They do not identify ethnicity, religion or family origins. No external validation or confidence intervals.|Pesos exploratorios condicionados a las fuentes elegidas. No identifican etnia, religión ni origen familiar. Sin validación externa ni intervalos de confianza.
Painel HO reduzido: {v0} marcadores disponíveis. Build 37 conforme metadados herdados. O grupo judaico amplo é um proxy heterogêneo, sem validação como referência sefardita.|Reduced HO panel: {v0} available markers. Build 37 according to inherited metadata. The broad Jewish pool is heterogeneous and not validated as a Sephardic reference.|Panel HO reducido: {v0} marcadores disponibles. Build 37 según los metadatos heredados. El grupo judío amplio es heterogéneo y no está validado como referencia sefardí.
{v0} referências · {v1}|{v0} references · {v1}|{v0} referencias · {v1}
e mais {v0} populações|and {v0} more populations|y {v0} poblaciones más
Conferindo o RAW e harmonizando alelos…|Checking RAW and harmonizing alleles…|Revisando el RAW y armonizando alelos…
Estimando {v0} fontes com {v1} SNPs — ajuste {v2}/2…|Estimating {v0} sources using {v1} SNPs — fit {v2}/2…|Estimando {v0} fuentes con {v1} SNPs — ajuste {v2}/2…
Calculando o resumo e preparando o relatório…|Calculating summary and preparing report…|Calculando el resumen y preparando el informe…
Escolha entre 2 e 16 fontes para comparar.|Choose between 2 and 16 sources to compare.|Elige entre 2 y 16 fuentes para comparar.
Cada fonte precisa de um nome único, com até 100 caracteres.|Each source needs a unique name of up to 100 characters.|Cada fuente necesita un nombre único de hasta 100 caracteres.
Uma população está em duas fontes: {v0}|A population appears in two sources: {v0}|Una población aparece en dos fuentes: {v0}
Selecione referências distintas para {v0}|Select distinct references for {v0}|Selecciona referencias distintas para {v0}
O RAW declara build 38; o painel está em build 37.|The RAW declares build 38; the panel uses build 37.|El RAW declara build 38; el panel usa build 37.
Este painel usa apenas build 37.|This panel only uses build 37.|Este panel solo usa build 37.
O arquivo excede 40 MB. Envie somente o RAW de uma pessoa.|The file exceeds 40 MB. Upload only one person's RAW.|El archivo supera los 40 MB. Sube el RAW de una sola persona.
O RAW descompactado excede 40 MB.|The decompressed RAW exceeds 40 MB.|El RAW descomprimido supera los 40 MB.
O ZIP deve conter exatamente um RAW .txt, .csv ou .tsv.|The ZIP must contain exactly one .txt, .csv or .tsv RAW.|El ZIP debe contener exactamente un RAW .txt, .csv o .tsv.
Poucos SNPs aproveitados (<5.000); o ajuste pode ser muito instável.|Few SNPs retained (<5,000); the fit may be highly unstable.|Pocos SNPs retenidos (<5.000); el ajuste puede ser muy inestable.
Fontes com menos de 5 indivíduos: {v0}|Sources with fewer than 5 individuals: {v0}|Fuentes con menos de 5 individuos: {v0}
DEMONSTRAÇÃO: genótipos simulados sob as hipóteses do próprio modelo; sem significado pessoal.|DEMONSTRATION: genotypes simulated under the model's own assumptions; no personal meaning.|DEMOSTRACIÓN: genotipos simulados bajo los supuestos del propio modelo; sin significado personal.
'''
MESSAGES={}
for line in _DATA.strip().splitlines():
    pt,en,es=line.split('|');MESSAGES[pt]={'en':en,'es':es}

for _pt,(_en,_es) in {'{v0} · {v1} · {v2} referências': (' {v0} · {v1} · {v2} references', '{v0} · {v1} · {v2} referencias'), 'Pesos exploratórios condicionais às referências. Sem validação externa ou intervalos de confiança.': ('Exploratory weights conditional on references. No external validation or confidence intervals.', 'Pesos exploratorios condicionados a las referencias. Sin validación externa ni intervalos de confianza.'), 'Não confirmam etnia, religião ou origem familiar. O grupo judaico amplo é um proxy heterogêneo, não uma referência sefardita validada.': ('They do not confirm ethnicity, religion or family origins. The broad Jewish pool is heterogeneous, not a validated Sephardic reference.', 'No confirman etnia, religión ni origen familiar. El grupo judío amplio es heterogéneo, no una referencia sefardí validada.'), 'Há alertas de qualidade; consulte o relatório HTML/JSON.': ('Quality alerts are available in the HTML/JSON report.', 'Hay alertas de calidad; consulta el informe HTML/JSON.'), 'Código e instruções': ('Code and instructions', 'Código e instrucciones'), 'Fonte atribuída ao painel: AADR': ('Panel source attribution: AADR', 'Fuente atribuida al panel: AADR')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'Nova fonte {v0}': ('New source {v0}', 'Nueva fuente {v0}'), 'Categoria inválida para a fonte {v0}': ('Invalid category for source {v0}', 'Categoría inválida para la fuente {v0}'), 'Referências ausentes: {v0}': ('Missing references: {v0}', 'Referencias ausentes: {v0}'), 'Escolha uma população do catálogo.': ('Choose a population from the catalog.', 'Elige una población del catálogo.'), 'Escolha uma fonte para substituir.': ('Choose a source to replace.', 'Elige una fuente a reemplazar.'), 'Use no máximo 16 fontes. Remova uma antes de adicionar.': ('Use at most 16 sources. Remove one before adding.', 'Usa un máximo de 16 fuentes. Elimina una antes de añadir.'), 'Ação inválida.': ('Invalid action.', 'Acción inválida.'), 'O JSON precisa conter uma lista de fontes em sources.': ('The JSON must include a list of sources in sources.', 'El JSON debe contener una lista de fuentes en sources.'), 'Os parâmetros do modelo estão fora dos limites permitidos.': ('Model settings are outside the allowed limits.', 'Los parámetros del modelo están fuera de los límites permitidos.'), 'O painel foi alterado ou está incompleto. Reextraia o pacote original.': ('The reference panel was modified or is incomplete. Restore the original panel.', 'El panel fue modificado o está incompleto. Restaura el panel original.'), 'Não foi possível ler o texto do RAW.': ('Unable to read the RAW text.', 'No se pudo leer el texto del RAW.'), 'Este painel aceita apenas GRCh37/b37. Converta as coordenadas antes de analisar.': ('This panel only accepts GRCh37/b37. Convert coordinates before analyzing.', 'Este panel solo acepta GRCh37/b37. Convierte las coordenadas antes del análisis.'), 'Nenhum genótipo autossômico válido. Use RAW Ancestry, 23andMe ou MyHeritage, não G25/K36.': ('No valid autosomal genotypes found. Use an Ancestry, 23andMe or MyHeritage RAW, not G25/K36.', 'No se encontraron genotipos autosómicos válidos. Usa un RAW Ancestry, 23andMe o MyHeritage, no G25/K36.'), 'Apenas {v0} SNPs compatíveis. Verifique formato, rsIDs e build 37; mínimo técnico: 200.': ('Only {v0} compatible SNPs. Check format, rsIDs and build 37; technical minimum: 200.', 'Solo {v0} SNPs compatibles. Revisa formato, rsIDs y build 37; mínimo técnico: 200.'), 'Restaram {v0} SNPs após filtros. Reduza fontes com pouca cobertura ou use outro RAW compatível.': ('{v0} SNPs remain after filtering. Reduce low-coverage sources or use another compatible RAW.', 'Quedan {v0} SNPs tras los filtros. Reduce fuentes con poca cobertura o usa otro RAW compatible.'), 'A otimização não convergiu. Reduza fontes próximas e tente novamente. {v0}': ('Optimization did not converge. Reduce closely related sources and retry. {v0}', 'La optimización no convergió. Reduce fuentes cercanas y vuelve a intentar. {v0}'), 'Não há intervalos físicos suficientes entre os SNPs compatíveis.': ('Insufficient physical intervals between compatible SNPs.', 'No hay suficientes intervalos físicos entre los SNPs compatibles.'), 'Menos de 20 autossomos representados; o resumo não cobre todo o conjunto autossômico.': ('Fewer than 20 autosomes represented; the summary does not cover the full autosomal set.', 'Menos de 20 autosomas representados; el resumen no cubre todo el conjunto autosómico.'), 'Somente um dos dois ajustes convergiu; revise a sensibilidade do painel.': ('Only one of two fits converged; review panel sensitivity.', 'Solo uno de los dos ajustes convergió; revisa la sensibilidad del panel.'), 'Os pontos iniciais produziram pesos com diferença de até {v0} pontos percentuais.': ('Starting points produced weights differing by up to {v0} percentage points.', 'Los puntos iniciales produjeron pesos con diferencias de hasta {v0} puntos porcentuales.'), 'Parâmetros avançados fora dos limites permitidos.': ('Advanced settings outside allowed limits.', 'Parámetros avanzados fuera de los límites permitidos.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'Ibérico — Peninsular': ('Iberian — Peninsular', 'Ibérico — Peninsular'), 'Ibérico — Atlântico': ('Iberian — Atlantic', 'Ibérico — Atlántico'), 'Outros Europeus — Norte/Central': ('Others Europeans — North/Central', 'Otros europeos — Norte/Centro'), 'Golfo da Guiné': ('Gulf of Guinea', 'Golfo de Guinea'), 'Bantos Ocidentais': ('Western Bantu', 'Bantúes occidentales'), 'Bantos Orientais': ('Eastern Bantu', 'Bantúes orientales'), 'Caçadores-coletores da África Central': ('Central African hunter-gatherers', 'Cazadores-recolectores de África Central'), 'Caçadores-coletores da África Austral': ('Southern African hunter-gatherers', 'Cazadores-recolectores de África austral'), 'Indígenas Americanos': ('Indigenous Americans', 'Indígenas americanos'), 'Canárias': ('Canary Islands', 'Canarias'), 'Referências disponíveis: Atlântico usa apenas Canárias (n=2); Golfo da Guiné usa Yoruba e Igbo; Bantos Ocidentais usa Kongo (n=1); Bantos Orientais usa referências do Quênia. Faltam Açores, Ghana, Umbundu e Moçambique. O primeiro grupo é peninsular, não insular. As fontes com poucos indivíduos exigem cautela.': ('Available references: Atlantic uses Canary Islands only (n=2); Gulf of Guinea uses Yoruba and Igbo; Western Bantu uses Kongo (n=1); Eastern Bantu uses Kenyan references. Azores, Ghana, Umbundu and Mozambique are missing. The first group is peninsular, not insular. Sources with few individuals require caution.', 'Referencias disponibles: Atlántico solo usa Canarias (n=2); Golfo de Guinea usa Yoruba e Igbo; Bantúes occidentales usa Kongo (n=1); Bantúes orientales usa referencias de Kenia. Faltan Azores, Ghana, Umbundu y Mozambique. El primer grupo es peninsular, no insular. Las fuentes con pocos individuos requieren cautela.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'O grupo judaico amplo é uma aproximação heterogênea, não uma referência sefardita validada. Não há referência judaica libanesa. As amostras efetivamente usadas aparecem em cada fonte.': ('The broad Jewish pool is a heterogeneous proxy, not a validated Sephardic reference. No Lebanese Jewish reference is available. The actual samples are listed in each source.', 'El grupo judío amplio es un proxy heterogéneo, no una referencia sefardí validada. No hay una referencia judía libanesa. Las muestras usadas se muestran en cada fuente.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'Atlântico: 416 canários modernos de sete ilhas, com no máximo 4.291 SNPs em comum com o painel antes dos filtros do RAW. Mais indivíduos não garantem maior acurácia; o total de SNPs utilizados diminui. A fonte canária é miscigenada e não equivale a europeu puro. Bantos Ocidentais: Kongo (n=1) e Umbundu (n=20). Bantos Orientais: Quênia (n=14) e Moçambique (n=161). Açores e Ghana continuam ausentes.': ('Atlantic: 416 modern Canary Islanders from seven islands, with at most 4,291 SNPs shared with the panel before RAW filters. More individuals do not guarantee greater accuracy; fewer SNPs are retained. The Canary source is admixed and does not equal exclusively European ancestry. Western Bantu: Kongo (n=1) and Umbundu (n=20). Eastern Bantu: Kenya (n=14) and Mozambique (n=161). Azores and Ghana remain absent.', 'Atlántico: 416 canarios modernos de siete islas, con un máximo de 4.291 SNPs compartidos con el panel antes de los filtros del RAW. Más individuos no garantizan mayor precisión; se retienen menos SNPs. La fuente canaria es mestiza y no equivale a ascendencia exclusivamente europea. Bantúes occidentales: Kongo (n=1) y Umbundu (n=20). Bantúes orientales: Kenia (n=14) y Mozambique (n=161). Azores y Ghana siguen ausentes.'), 'Canárias 2018 — {v0}': ('Canary Islands 2018 — {v0}', 'Canarias 2018 — {v0}')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'O catálogo agora inclui referências de Angola e Moçambique e 416 canários modernos. Açores e Ghana continuam ausentes; Kongo continua com um indivíduo. Os tamanhos amostrais e a cobertura de SNPs são mostrados nas fontes e nos resultados.': ('The catalog now includes Angolan and Mozambican references and 416 modern Canary Islanders. Azores and Ghana remain absent; Kongo still has one individual. Sample sizes and SNP coverage are shown in sources and results.', 'El catálogo ahora incluye referencias de Angola y Mozambique y 416 canarios modernos. Azores y Ghana siguen ausentes; Kongo mantiene un individuo. Los tamaños de muestra y la cobertura de SNPs se muestran en las fuentes y resultados.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'O painel usa 28.228 loci autossômicos de base e reúne referências AADR v66, Canárias 2018 e Angola/Moçambique 2019. O número de SNPs compartilhados varia entre estudos. As novas fontes foram harmonizadas por rsID, cromossomo, posição e alelos em build 37.': ('The panel uses 28,228 base autosomal loci and combines AADR v66, Canary Islands 2018 and Angola/Mozambique 2019 references. Shared SNP counts vary between studies. New sources were harmonized by rsID, chromosome, position and alleles in build 37.', 'El panel usa 28.228 loci autosómicos de base y combina referencias AADR v66, Canarias 2018 y Angola/Mozambique 2019. El número de SNPs compartidos varía entre estudios. Las nuevas fuentes se armonizaron por rsID, cromosoma, posición y alelos en build 37.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

for _pt,(_en,_es) in {'Ibérico: referências continentais, sem subdivisão atlântica e sem amostras de Canárias ou Açores. Outros Europeus — Norte/Central mantém outras referências europeias. Bantos Ocidentais: Kongo (n=1) e Umbundu (n=20). Bantos Orientais: Quênia (n=14) e Moçambique (n=161). Ghana continua ausente.': ('Iberian: mainland references, without an Atlantic subdivision or Canary Islands/Azores samples. Others Europeans — North/Central retains other European references. Western Bantu: Kongo (n=1) and Umbundu (n=20). Eastern Bantu: Kenya (n=14) and Mozambique (n=161). Ghana remains absent.', 'Ibérico: referencias continentales, sin subdivisión atlántica ni muestras de Canarias o Azores. Europeo amplio mantiene otras referencias europeas. Bantúes occidentales: Kongo (n=1) y Umbundu (n=20). Bantúes orientales: Kenia (n=14) y Mozambique (n=161). Ghana sigue ausente.')}.items():
    MESSAGES[_pt]={"en":_en,"es":_es}

MESSAGES.update({'Ibérico: 172 referências continentais e 2 canárias HO, sem subdivisão atlântica. Outros Europeus — Norte/Central: 95 referências do norte/oeste europeu; não reúne mais Bálcãs, leste europeu ou Mediterrâneo. Os 416 canários de 2018 ficam disponíveis apenas para seleção manual. Faltam portugueses modernos, Açores, Madeira e alemães modernos. Bantos Ocidentais: Kongo (n=1) e Umbundu (n=20). Bantos Orientais: Quênia (n=14) e Moçambique (n=161). Ghana continua ausente.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references, without an Atlantic subdivision. Others Europeans — North/Central: 95 northern/western European references; no longer pools Balkan, eastern European or Mediterranean samples. The 416 Canary Islanders from 2018 remain available only for manual selection. Modern Portuguese, Azorean, Madeiran and modern German references are missing. Western Bantu: Kongo (n=1) and Umbundu (n=20). Eastern Bantu: Kenya (n=14) and Mozambique (n=161). Ghana remains absent.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO, sin subdivisión atlántica. Europeo amplio: 95 referencias del norte/oeste europeo; ya no agrupa los Balcanes, Europa oriental ni el Mediterráneo. Los 416 canarios de 2018 están disponibles solo para selección manual. Faltan referencias portuguesas modernas, de Azores, Madeira y alemanas modernas. Bantúes occidentales: Kongo (n=1) y Umbundu (n=20). Bantúes orientales: Kenia (n=14) y Mozambique (n=161). Ghana sigue ausente.'}, 'Spanish — adicionais': {'en': 'Spanish — additional', 'es': 'Españoles — adicionales'}, 'Galician — adicionais': {'en': 'Galician — additional', 'es': 'Gallegos — adicionales'}, 'Castilla y León — adicionais': {'en': 'Castile and León — additional', 'es': 'Castilla y León — adicionales'}, 'Extremadura — adicionais': {'en': 'Extremadura — additional', 'es': 'Extremadura — adicionales'}})

MESSAGES.update({'Mediterrâneo': {'en': 'Mediterranean', 'es': 'Mediterráneo'}, 'Ibérico: 172 referências continentais e 2 canárias HO. Outros Europeus — Norte/Central: apenas ingleses (n=66); irlandeses e alemães modernos ainda ausentes. Mediterrâneo: Grécia e Itália (n=73). Bantos Ocidentais: Kongo, Umbundu, Nyaneka e Ganguela (n=40). Proxy judaico amplo: inclui também judeus marroquinos e tunisianos (n=48), sem validação como referência sefardita. Faltam portugueses modernos, Açores, Madeira e Ghana.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references. Others Europeans — North/Central: English only (n=66); modern Irish and German references are still missing. Mediterranean: Greece and Italy (n=73). Western Bantu: Kongo, Umbundu, Nyaneka and Ganguela (n=40). Broad Jewish proxy: now also includes Moroccan and Tunisian Jews (n=48), without validation as a Sephardic reference. Modern Portuguese, Azores, Madeira and Ghana references remain missing.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO. Europeo amplio: solo ingleses (n=66); faltan referencias irlandesas y alemanas modernas. Mediterráneo: Grecia e Italia (n=73). Bantúes occidentales: Kongo, Umbundu, Nyaneka y Ganguela (n=40). Proxy judío amplio: incluye también judíos marroquíes y tunecinos (n=48), sin validación como referencia sefardí. Faltan referencias portuguesas modernas, de Azores, Madeira y Ghana.'}, 'Valores abaixo de 0,01% aparecem em branco; os valores integrais permanecem no JSON de auditoria, sem renormalização.': {'en': 'Values below 0.01% are displayed as blank; full values remain in the audit JSON, without renormalization.', 'es': 'Los valores inferiores al 0,01% aparecen en blanco; los valores completos se conservan en el JSON de auditoría, sin renormalización.'}, 'English — adicionais': {'en': 'English — additional', 'es': 'English — adicionales'}, 'English Cornwall — adicionais': {'en': 'English Cornwall — additional', 'es': 'English Cornwall — adicionales'}, 'English Kent — adicionais': {'en': 'English Kent — additional', 'es': 'English Kent — adicionales'}, 'English Cornwall/Devon — adicionais': {'en': 'English Cornwall/Devon — additional', 'es': 'English Cornwall/Devon — adicionales'}})

MESSAGES.update({'Judeu Sefardita/Mizharim': {'en': 'Sephardic/Mizrahi Jewish', 'es': 'Judío sefardí/mizrají'}, 'Judeu Ashkenazi': {'en': 'Ashkenazi Jewish', 'es': 'Judío asquenazí'}, 'Esan (ESN)': {'en': 'Esan (ESN)', 'es': 'Esan (ESN)'}, 'Componentes abaixo de 0,01% são ocultados; os demais aparecem em ordem decrescente dentro de cada grupo. Totais e valores integrais permanecem sem renormalização no JSON de auditoria.': {'en': 'Components below 0.01% are hidden; the others appear in descending order within each group. Totals and full values remain unrenormalized in the audit JSON.', 'es': 'Se ocultan los componentes inferiores al 0,01%; los demás aparecen en orden descendente dentro de cada grupo. Los totales y valores completos se conservan sin renormalizar en el JSON de auditoría.'}, 'Judeu Sefardita/Mizharim é um proxy heterogêneo e inclui Druze como comparação não judaica; não é uma referência sefardita validada. Judeu Ashkenazi usa uma referência judaica própria, separada.': {'en': 'Sephardic/Mizrahi Jewish is a heterogeneous proxy and includes Druze as a non-Jewish comparison; it is not a validated Sephardic reference. Ashkenazi Jewish uses its own separate Jewish reference.', 'es': 'Judío sefardí/mizrají es un proxy heterogéneo e incluye a los drusos como comparación no judía; no es una referencia sefardí validada. Judío asquenazí utiliza una referencia judía propia y separada.'}, 'Ibérico: 172 referências continentais e 2 canárias HO. Outros Europeus — Norte/Central: apenas ingleses (n=66); irlandeses e alemães modernos ainda ausentes. Mediterrâneo: somente Itália (n=37). Golfo da Guiné: Yoruba e Esan (n=29), sem Igbo; Ghana, Togo e Benim ainda ausentes. Bantos Ocidentais: Kongo, Umbundu, Nyaneka e Ganguela (n=40). Judeu Sefardita/Mizharim: proxy com Druze (n=79). Judeu Ashkenazi: separado em Europeu (n=8). Faltam portugueses modernos, Açores e Madeira.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references. Others Europeans — North/Central: English only (n=66); modern Irish and German references are still missing. Mediterranean: Italy only (n=37). Gulf of Guinea: Yoruba and Esan (n=29), without Igbo; Ghana, Togo and Benin are still missing. Western Bantu: Kongo, Umbundu, Nyaneka and Ganguela (n=40). Sephardic/Mizrahi Jewish: proxy including Druze (n=79). Ashkenazi Jewish: separately under European (n=8). Modern Portuguese, Azores and Madeira references remain missing.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO. Europeo amplio: solo ingleses (n=66); faltan referencias irlandesas y alemanas modernas. Mediterráneo: solo Italia (n=37). Golfo de Guinea: Yoruba y Esan (n=29), sin Igbo; faltan Ghana, Togo y Benín. Bantúes occidentales: Kongo, Umbundu, Nyaneka y Ganguela (n=40). Judío sefardí/mizrají: proxy con drusos (n=79). Judío asquenazí: separado en Europeo (n=8). Faltan referencias portuguesas modernas, de Azores y Madeira.'}})

MESSAGES.update({'Componentes abaixo de 0,01% são ocultados. Grupos e componentes aparecem do maior para o menor. Totais e valores integrais permanecem sem renormalização no JSON de auditoria.': {'en': 'Components below 0.01% are hidden. Groups and components appear from largest to smallest. Totals and full values remain unrenormalized in the audit JSON.', 'es': 'Se ocultan los componentes inferiores al 0,01%. Los grupos y componentes aparecen de mayor a menor. Los totales y valores completos se conservan sin renormalizar en el JSON de auditoría.'}, 'Comparar referências bantu': {'en': 'Compare Bantu references', 'es': 'Comparar referencias bantúes'}, 'Compara Quênia + Moçambique, Quênia somente e Moçambique somente, com os mesmos SNPs. O relatório principal permanece independente dessa comparação.': {'en': 'Compares Kenya + Mozambique, Kenya only and Mozambique only, using the same SNPs. The main report remains independent of this comparison.', 'es': 'Compara Kenia + Mozambique, solo Kenia y solo Mozambique, con los mismos SNPs. El informe principal permanece independiente de esta comparación.'}, 'A comparação refaz os três ajustes nos SNPs comuns; o cenário completo pode diferir do relatório principal.': {'en': 'The comparison refits all three scenarios on shared SNPs; the full-panel scenario may differ from the main report.', 'es': 'La comparación repite los tres ajustes con SNPs comunes; el escenario completo puede diferir del informe principal.'}, 'O grupo oriental tem 14 referências do Quênia e 161 de Moçambique. A auditoria encontrou dificuldade para separar os grupos ocidental e oriental; esta comparação mede sensibilidade, não acurácia.': {'en': 'The eastern group has 14 Kenyan and 161 Mozambican references. The audit found difficulty separating western and eastern groups; this comparison measures sensitivity, not accuracy.', 'es': 'El grupo oriental tiene 14 referencias de Kenia y 161 de Mozambique. La auditoría encontró dificultades para separar los grupos occidental y oriental; esta comparación mide sensibilidad, no precisión.'}, 'Executar comparação bantu': {'en': 'Run Bantu comparison', 'es': 'Ejecutar comparación bantú'}, 'Comparando referências bantu…': {'en': 'Comparing Bantu references…', 'es': 'Comparando referencias bantúes…'}, 'Referências orientais': {'en': 'Eastern references', 'es': 'Referencias orientales'}, 'Total bantu': {'en': 'Total Bantu', 'es': 'Total bantú'}, 'Total subsaariano': {'en': 'Total sub-Saharan', 'es': 'Total subsahariano'}, 'Baixar comparação JSON': {'en': 'Download comparison JSON', 'es': 'Descargar comparación JSON'}, 'Quênia + Moçambique': {'en': 'Kenya + Mozambique', 'es': 'Kenia + Mozambique'}, 'Quênia sem Moçambique': {'en': 'Kenya without Mozambique', 'es': 'Kenia sin Mozambique'}, 'Moçambique sem Quênia': {'en': 'Mozambique without Kenya', 'es': 'Mozambique sin Kenia'}, 'O diagnóstico requer as fontes bantu do modelo América Latina padrão.': {'en': 'The diagnostic requires the Bantu sources from the standard Latin America model.', 'es': 'El diagnóstico requiere las fuentes bantúes del modelo estándar de América Latina.'}, 'Poucos SNPs comuns para comparar as referências bantu.': {'en': 'Too few shared SNPs to compare Bantu references.', 'es': 'Muy pocos SNPs comunes para comparar las referencias bantúes.'}, 'As comparações não usaram os mesmos SNPs.': {'en': 'The comparisons did not use identical SNPs.', 'es': 'Las comparaciones no utilizaron los mismos SNPs.'}})

MESSAGES.update({'Ibérico: 172 referências continentais e 2 canárias HO. Outros Europeus — Norte/Central: apenas ingleses (n=66); irlandeses e alemães modernos ainda ausentes. Mediterrâneo: somente Itália (n=37). Golfo da Guiné: Yoruba e Esan (n=29), sem Igbo; Ghana, Togo e Benim ainda ausentes. Bantos Ocidentais: Kongo, Umbundu, Nyaneka e Ganguela (n=40). Bantos Orientais: somente Quênia (n=14), sem Moçambique no padrão. Judeu Sefardita/Mizharim: proxy com Druze (n=79). Judeu Ashkenazi: separado em Europeu (n=8). Faltam portugueses modernos, Açores e Madeira.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references. Others Europeans — North/Central: English only (n=66); modern Irish and German references are still missing. Mediterranean: Italy only (n=37). Gulf of Guinea: Yoruba and Esan (n=29), without Igbo; Ghana, Togo and Benin are still missing. Western Bantu: Kongo, Umbundu, Nyaneka and Ganguela (n=40). Eastern Bantu: Kenya only (n=14), without Mozambique in the default. Sephardic/Mizrahi Jewish: proxy including Druze (n=79). Ashkenazi Jewish: separately under European (n=8). Modern Portuguese, Azores and Madeira references remain missing.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO. Europeo amplio: solo ingleses (n=66); faltan referencias irlandesas y alemanas modernas. Mediterráneo: solo Italia (n=37). Golfo de Guinea: Yoruba y Esan (n=29), sin Igbo; faltan Ghana, Togo y Benín. Bantúes occidentales: Kongo, Umbundu, Nyaneka y Ganguela (n=40). Bantúes orientales: solo Kenia (n=14), sin Mozambique en el modelo predeterminado. Judío sefardí/mizrají: proxy con drusos (n=79). Judío asquenazí: separado en Europeo (n=8). Faltan referencias portuguesas modernas, de Azores y Madeira.'}, 'O padrão oriental usa somente 14 referências do Quênia. Moçambique participa apenas dos cenários opcionais desta comparação; o teste mede sensibilidade, não acurácia.': {'en': 'The eastern default uses only 14 Kenyan references. Mozambique appears only in optional comparison scenarios; the test measures sensitivity, not accuracy.', 'es': 'El modelo oriental predeterminado usa solo 14 referencias de Kenia. Mozambique participa únicamente en los escenarios opcionales de esta comparación; la prueba mide sensibilidad, no precisión.'}})

MESSAGES.update({
    'Dados insuficientes': {'en': 'Insufficient data', 'es': 'Datos insuficientes'},
    'Inconclusivo': {'en': 'Inconclusive', 'es': 'No concluyente'},
    'Não aplicável': {'en': 'Not applicable', 'es': 'No aplicable'},
    'Não disponível': {'en': 'Unavailable', 'es': 'No disponible'},
    'Build não suportado': {'en': 'Unsupported build', 'es': 'Build no compatible'},
})

MESSAGES.update({
    'Alemanha & Europa Central': {'en': 'Germany & Central Europe', 'es': 'Alemania & Europa Central'},
    'Península Itálica & Mediterrâneo': {'en': 'Italian Peninsula & Mediterranean', 'es': 'Península itálica & Mediterráneo'},
    'German': {'en': 'German', 'es': 'Alemán'},
})

MESSAGES.update({'Ibérico: 172 referências continentais e 2 canárias HO. Alemanha & Europa Central: referências alemãs e tchecas, sem ingleses no padrão. Península Itálica & Mediterrâneo: Calábria e Sicília (n=17), sem norte da Itália. Golfo da Guiné: Yoruba e Esan (n=29), sem Igbo; Ghana, Togo e Benim ainda ausentes. Bantos Ocidentais: Kongo, Umbundu, Nyaneka e Ganguela (n=40). Bantos Orientais: somente Quênia (n=14), sem Moçambique no padrão. Judeu Sefardita/Mizharim: proxy com Druze (n=79). Judeu Ashkenazi: separado em Europeu (n=8). Faltam portugueses modernos, Açores e Madeira.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references. Germany & Central Europe: German and Czech references, without English in the default. Italian Peninsula & Mediterranean: Calabria and Sicily (n=17), without northern Italy. Gulf of Guinea: Yoruba and Esan (n=29), without Igbo; Ghana, Togo and Benin are still missing. Western Bantu: Kongo, Umbundu, Nyaneka and Ganguela (n=40). Eastern Bantu: Kenya only (n=14), without Mozambique in the default. Sephardic/Mizrahi Jewish: proxy including Druze (n=79). Ashkenazi Jewish: separately under European (n=8). Modern Portuguese, Azores and Madeira references remain missing.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO. Alemania & Europa Central: referencias alemanas y checas, sin ingleses en el modelo predeterminado. Península itálica & Mediterráneo: Calabria y Sicilia (n=17), sin el norte de Italia. Golfo de Guinea: Yoruba y Esan (n=29), sin Igbo; faltan Ghana, Togo y Benín. Bantúes occidentales: Kongo, Umbundu, Nyaneka y Ganguela (n=40). Bantúes orientales: solo Kenia (n=14), sin Mozambique en el modelo predeterminado. Judío sefardí/mizrají: proxy con drusos (n=79). Judío asquenazí: separado en Europeo (n=8). Faltan referencias portuguesas modernas, de Azores y Madeira.'}})

MESSAGES.update({'Ibérico: 172 referências continentais e 2 canárias HO. Alemanha & Europa Central: referências alemãs e tchecas, sem ingleses no padrão. Os alemães complementam apenas os SNPs medidos; a cobertura obrigatória é tcheca. Península Itálica & Mediterrâneo: Calábria e Sicília (n=17), sem norte da Itália. Golfo da Guiné: Yoruba e Esan (n=29), sem Igbo; Ghana, Togo e Benim ainda ausentes. Bantos Ocidentais: Kongo, Umbundu, Nyaneka e Ganguela (n=40). Bantos Orientais: somente Quênia (n=14), sem Moçambique no padrão. Judeu Sefardita/Mizharim: proxy com Druze (n=79). Judeu Ashkenazi: separado em Europeu (n=8). Faltam portugueses modernos, Açores e Madeira.': {'en': 'Iberian: 172 mainland and 2 HO Canary Islander references. Germany & Central Europe: German and Czech references, without English in the default. Germans supplement measured SNPs only; required coverage comes from the Czech reference. Italian Peninsula & Mediterranean: Calabria and Sicily (n=17), without northern Italy. Gulf of Guinea: Yoruba and Esan (n=29), without Igbo; Ghana, Togo and Benin are still missing. Western Bantu: Kongo, Umbundu, Nyaneka and Ganguela (n=40). Eastern Bantu: Kenya only (n=14), without Mozambique in the default. Sephardic/Mizrahi Jewish: proxy including Druze (n=79). Ashkenazi Jewish: separately under European (n=8). Modern Portuguese, Azores and Madeira references remain missing.', 'es': 'Ibérico: 172 referencias continentales y 2 canarias HO. Alemania & Europa Central: referencias alemanas y checas, sin ingleses en el modelo predeterminado. Los alemanes complementan solo los SNP medidos; la cobertura obligatoria procede de la referencia checa. Península itálica & Mediterráneo: Calabria y Sicilia (n=17), sin el norte de Italia. Golfo de Guinea: Yoruba y Esan (n=29), sin Igbo; faltan Ghana, Togo y Benín. Bantúes occidentales: Kongo, Umbundu, Nyaneka y Ganguela (n=40). Bantúes orientales: solo Kenia (n=14), sin Mozambique en el modelo predeterminado. Judío sefardí/mizrají: proxy con drusos (n=79). Judío asquenazí: separado en Europeo (n=8). Faltan referencias portuguesas modernas, de Azores y Madeira.'}, 'Cobertura das referências nos SNPs usados': {'en': 'Reference coverage at analyzed SNPs', 'es': 'Cobertura de referencias en los SNP analizados'}, 'Referências selecionadas': {'en': 'Selected references', 'es': 'Referencias seleccionadas'}, 'Indivíduos medidos por SNP (mínimo)': {'en': 'Measured individuals per SNP (minimum)', 'es': 'Individuos medidos por SNP (mínimo)'}, 'Indivíduos medidos por SNP (mediana)': {'en': 'Measured individuals per SNP (median)', 'es': 'Individuos medidos por SNP (mediana)'}, 'Indivíduos medidos por SNP (máximo)': {'en': 'Measured individuals per SNP (maximum)', 'es': 'Individuos medidos por SNP (máximo)'}, 'Referências opcionais precisam pertencer à fonte e deixar uma população obrigatória.': {'en': 'Optional references must belong to the source and leave one required population.', 'es': 'Las referencias opcionales deben pertenecer a la fuente y dejar una población obligatoria.'}})

_TEMPLATES=[]
for key,translations in MESSAGES.items():
    if '{v' in key:
        slots=re.findall(r'\{(v\d+)\}',key)
        pattern=re.escape(key)
        for slot in slots:pattern=pattern.replace(re.escape('{'+slot+'}'),f'(?P<{slot}>.+?)')
        _TEMPLATES.append((re.compile('^'+pattern+'$',re.S),translations))


def translate(text,language='pt',**values):
    if not isinstance(text,str):return text
    if language not in LANGUAGES:raise ValueError('Unsupported language')
    selected=MESSAGES.get(text,{}).get(language,text)
    if language!='pt' and selected==text:
        stripped=text.strip()
        if stripped in MESSAGES:
            selected=text.replace(stripped,MESSAGES[stripped].get(language,stripped))
        else:
            for pattern,translations in _TEMPLATES:
                match=pattern.fullmatch(text)
                if match:
                    selected=translations[language].format(**{k:translate(v,language) for k,v in match.groupdict().items()});break
    return selected.format(**values) if values else selected


def html_translation(markup,language='pt',protected=()):
    if language=='pt':return markup
    import html
    tokens={}
    for i,text in enumerate(protected):
        token=f'__RAW_PROTECTED_NAME_{i}__';tokens[token]=html.escape(text)
        if text:markup=markup.replace(html.escape(text),token)
    class Translator(HTMLParser):
        def __init__(self):super().__init__(convert_charrefs=False);self.parts=[];self.style=False
        def handle_starttag(self,tag,attrs):
            self.parts.append(self.get_starttag_text().replace('lang="pt-BR"',f'lang="{language}"'))
            if tag in ('style','script'):self.style=True
        def handle_endtag(self,tag):
            self.parts.append(f'</{tag}>')
            if tag in ('style','script'):self.style=False
        def handle_data(self,data):self.parts.append(data if self.style else translate(data,language))
        def handle_entityref(self,name):self.parts.append('&'+name+';')
        def handle_charref(self,name):self.parts.append('&#'+name+';')
        def handle_decl(self,decl):self.parts.append('<!'+decl+'>')
    parser=Translator();parser.feed(markup);result=''.join(parser.parts)
    for token,text in tokens.items():result=result.replace(token,text)
    return result
