"""Localized names and purposes. Internal identifiers remain stable in saved files."""
import caribe as cb
from cone_sul import CONE_SUL_COLONIAL, CONE_SUL_MODERN, CONE_EXPANDED_NOTE
import turquia_caucaso as tc
from perfis import PORTUGAL_TRIAL, REGIONAL_TRIAL

TEXT={}
WHY={}
def text(pt,en,es,key=None):
    TEXT[pt if key is None else key]={'pt':pt,'en':en,'es':es}
    return pt


def model(key,names,purpose):
    text(*names,key=key)
    WHY[key]=text(*purpose)


model('Brasil - Sem Amostras de Imigrantes Recentes',
      ('Colonial — Base ibérica','Colonial — Iberian baseline','Colonial — Base ibérica'),
      ('Para começar sem separar a imigração europeia recente. Compara referências ibéricas, africanas, indígenas brasileiras e judaicas.',
       'Start here to compare Iberian, African, Indigenous Brazilian and Jewish references without separate sources for recent European immigration.',
       'Compara referencias ibéricas, africanas, indígenas brasileñas y judías sin separar la inmigración europea reciente.'))
model('Brasil - Amostra com Imigrantes Recentes',
      ('Moderno — Imigração europeia ampla','Modern — Broad European immigration','Moderno — Inmigración europea amplia'),
      ('Amplia a comparação com a Europa Central e Oriental e a Itália. Usa uma seleção peninsular menor que a do modelo colonial.',
       'Expands coverage of Central and Eastern Europe and Italy. Uses a smaller mainland Iberian panel than the colonial model.',
       'Amplía la comparación con Europa central y oriental e Italia. Usa un panel ibérico peninsular menor que el colonial.'))
model('Brasil - Imigrantes Controlados',
      ('Moderno — Base ibérica ampla e imigração reduzida','Modern — Broad Iberian panel with smaller immigrant groups','Moderno — Base ibérica amplia e inmigración reducida'),
      ('Mantém a base ibérica ampla e reduz as amostras alemãs e eslavas para comparar o efeito desses grupos.',
       'Keeps the broad Iberian panel and uses smaller German and Slavic groups to test sensitivity to those references.',
       'Mantiene la base ibérica amplia y reduce los grupos alemán y eslavo para comparar su influencia.'))
model('Amostras imigrantes controladas (Outlier Brasileiros)',
      ('Moderno — Imigração europeia com França','Modern — European immigration including France','Moderno — Inmigración europea con Francia'),
      ('Acrescenta a Bretanha francesa à base ibérica ampla para verificar se a referência francesa muda a distribuição europeia.',
       'Adds Brittany to the broad Iberian panel to test how a French reference changes the European estimates.',
       'Añade Bretaña a la base ibérica amplia para evaluar cómo cambia la distribución europea con una referencia francesa.'))
model('Brasil - Imigrantes Supercontrolados (experimental)',
      ('Comparação — Imigração europeia mínima','Comparison — Minimal immigrant panel','Comparación — Inmigración europea mínima'),
      ('Usa pequenos grupos da Alemanha, Itália e Polônia e uma referência asquenaze. A cobertura alemã limita os SNPs deste modelo.',
       'Uses small German, Italian and Polish groups and one Ashkenazi reference. German coverage limits the available SNPs.',
       'Usa grupos pequeños de Alemania, Italia y Polonia y una referencia asquenazí. La cobertura alemana limita los SNP.'))
model('Brasil - Sem Imigrantes & Indigena/Judeu Controlado',
      ('Comparação — Base colonial e painel judaico reduzido','Comparison — Colonial baseline with fewer Jewish references','Comparación — Base colonial y panel judío reducido'),
      ('Mantém o painel indígena brasileiro e reduz as referências judaicas a uma asquenaze e oito sefarditas.',
       'Keeps the Indigenous Brazilian panel and reduces the Jewish references to one Ashkenazi and eight Sephardic individuals.',
       'Mantiene el panel indígena brasileño y reduce las referencias judías a una asquenazí y ocho sefardíes.'))
model(CONE_SUL_COLONIAL,
      ('Colonial — Base ibérica e Cone Sul pré-colonial','Colonial — Iberia and the precolonial Southern Cone','Colonial — Iberia y Cono Sur precolonial'),
      ('Compara o painel ibérico com referências indígenas pré-coloniais do Chile, da Argentina e do Uruguai, além dos demais grupos coloniais.',
       'Compares Iberian references with precolonial Indigenous samples from Chile, Argentina and Uruguay and other colonial reference groups.',
       'Compara la base ibérica con referencias indígenas precoloniales de Chile, Argentina y Uruguay y otros grupos coloniales.'))
model(CONE_SUL_MODERN,
      ('Moderno — Imigração europeia e asquenaze','Modern — European and Ashkenazi immigration','Moderno — Inmigración europea y asquenazí'),
      ('Acrescenta Itália, Alemanha, Europa Oriental e uma fonte asquenaze à base colonial. A referência alemã cobre menos SNPs.',
       'Adds Italian, German, Eastern European and Ashkenazi references to the colonial baseline. German coverage limits the SNP count.',
       'Añade Italia, Alemania, Europa oriental y una fuente asquenazí a la base colonial. La referencia alemana cubre menos SNP.'))
model(cb.COLONIAL,
      ('Colonial — Base ibérica e seis ilhas do Caribe','Colonial — Iberia and six Caribbean islands','Colonial — Iberia y seis islas del Caribe'),
      ('Usa seis grupos indígenas pré-coloniais do Caribe para uma comparação regional, com referências africanas, ibéricas e sefarditas.',
       'Compares six precolonial Indigenous Caribbean groups alongside African, Iberian and Sephardic references.',
       'Compara seis grupos indígenas precoloniales del Caribe con referencias africanas, ibéricas y sefardíes.'))
model(cb.MODERN,
      ('Moderno — Caribe e imigração europeia','Modern — Caribbean and European immigration','Moderno — Caribe e inmigración europea'),
      ('Mantém as seis ilhas caribenhas e acrescenta referências italianas, alemãs e eslavas. A cobertura alemã reduz os SNPs disponíveis.',
       'Keeps all six Caribbean islands and adds Italian, German and Slavic references. German coverage limits the SNP count.',
       'Mantiene las seis islas caribeñas y añade referencias italianas, alemanas y eslavas. La cobertura alemana limita los SNP.'))
model(cb.DOMINICAN,
      ('Dominicano — Base colonial de Quisqueya','Dominican — Colonial Quisqueya baseline','Dominicano — Base colonial de Quisqueya'),
      ('Usa cinco referências indígenas da atual República Dominicana e compara separadamente as sete ilhas canárias.',
       'Uses five Indigenous references from present-day Dominican Republic and compares the seven Canary Islands separately.',
       'Usa cinco referencias indígenas de la actual República Dominicana y compara las siete islas Canarias por separado.'))
model(cb.CRIOLLO,
      ('Dominicano — Ibéricos recentes (Criollo)','Dominican — Recent Iberian ancestry (Criollo)','Dominicano — Ascendencia ibérica reciente (criollo)'),
      ('Amplia o painel peninsular e reduz os grupos canários e subsaarianos em relação ao Dominicano. A comparação não data os antepassados.',
       'Expands the mainland Iberian panel and reduces the Canary Island and sub-Saharan groups relative to the Dominican baseline. This comparison cannot date ancestry.',
       'Amplía el panel peninsular y reduce los grupos canarios y subsaharianos frente al dominicano. La comparación no permite fechar la ascendencia.'))
model(tc.MODEL,
      ('Moderno — Turquia, Cáucaso e regiões vizinhas','Modern — Turkey, the Caucasus and neighboring regions','Moderno — Turquía, Cáucaso y regiones vecinas'),
      ('Compara localidades da Turquia, Armênia e Geórgia com outros grupos do Cáucaso e populações vizinhas. A localidade indica a coleta da amostra.',
       'Compares localities in Turkey, Armenia and Georgia with other Caucasus and neighboring populations. Locations describe sample collection.',
       'Compara localidades de Turquía, Armenia y Georgia con otros grupos del Cáucaso y poblaciones vecinas. La localidad indica el lugar de muestreo.'))
text('Caribe','Caribbean','Caribe',key=cb.REGION)
text(CONE_EXPANDED_NOTE,
     'The Southern Cone includes transitions only when all ten Chilean and Argentine references have calls. Ancient DNA can be damaged. Estimates are exploratory.',
     'El Cono Sur incluye transiciones solo si las diez referencias de Chile y Argentina tienen datos. El ADN antiguo puede estar dañado. Las estimaciones son exploratorias.')
SELECTION_WARNING=text(
    'Seleção desatualizada. A configuração anterior foi mantida. Selecione novamente.',
    'Outdated selection. Your previous settings were kept. Please select again.',
    'Selección desactualizada. Se mantuvo la configuración anterior. Vuelve a seleccionar.')
PROFILES={
    'base':text('Padrão do modelo','Model default','Predeterminado del modelo'),
    'peninsular':text('Ibérico Peninsular — 12 populações','Peninsular Iberian — 12 populations','Ibérico peninsular — 12 poblaciones'),
    'insular':text('Ibérico Insular — Canárias e Baleares','Insular Iberian — Canary and Balearic Islands','Ibérico insular — Canarias y Baleares'),
    'italy':text('Itália — Seis regiões','Italy — Six regions','Italia — Seis regiones'),
    'custom':text('Personalizado','Custom','Personalizado')}
DETAIL={
    'peninsular':text('Compara 12 populações peninsulares com o painel insular original.','Compares 12 mainland populations with the original island panel.','Compara 12 poblaciones peninsulares con el panel insular original.'),
    'insular':text('Compara sete ilhas canárias, Baleares e Menorca com cinco populações peninsulares. As Canárias entram nos SNPs em que há cobertura.',
        'Compares seven Canary Islands, the Balearic Islands and Menorca with five mainland groups. Canary samples contribute only at covered sites.',
        'Compara siete islas Canarias, Baleares y Menorca con cinco grupos peninsulares. Canarias contribuye solo donde hay cobertura.'),
    'italy':text('Compara Piemonte, Lombardia, Emília, Campânia, Calábria e Sicília em uma única fonte italiana.',
        'Compares Piedmont, Lombardy, Emilia, Campania, Calabria and Sicily within a single Italian source.',
        'Compara Piamonte, Lombardía, Emilia, Campania, Calabria y Sicilia dentro de una fuente italiana.'),
    'custom':text('A seleção de referências foi personalizada. Confira os grupos na aba Modelos.','The references have been customized. Check the groups in Models.','Se han personalizado las referencias. Revisa los grupos en Modelos.')}
for pt,en,es in [
    ('Perfil de referências','Reference profile','Perfil de referencias'),
    ('Balanceamento','Balancing','Equilibrio'),
    ('Distribuição por população','Population weighting','Ponderación por población'),
    ('Automática','Automatic','Automática'),
    ('Proporcional à amostra','By sample size','Proporcional a la muestra'),
    ('Fonte para ajustar','Source to adjust','Fuente para ajustar'),
    ('População para ajustar','Population to adjust','Población para ajustar'),
    ('Pessoas selecionadas','Selected individuals','Personas seleccionadas'),
    ('Pessoas disponíveis','Available individuals','Personas disponibles'),
    ('Peso no grupo','Weight within source','Peso dentro de la fuente'),
    ('Peso automático','Automatic weight','Peso automático'),
    ('Tamanho fixo','Fixed size','Tamaño fijo'),
    ('Restaurar balanceamento','Reset balancing','Restablecer equilibrio'),
    ('Recorte disponível','Available subset','Submuestra disponible'),
    ('Editar peso','Edit weight','Editar peso'),
    ('Usar peso manual','Set weight manually','Usar peso manual'),
    ('SNPs compatíveis','Matched SNPs','SNP compatibles'),
    ('Com cobertura','With coverage','Con cobertura'),
    ('SNPs usados','SNPs used','SNP usados'),
    ('Comparar perfis pode alterar os percentuais. Mais referências ou SNPs próximos não garantem maior precisão.',
     'Switching panels can change estimates. More references or closely spaced SNPs do not guarantee greater accuracy.',
     'Cambiar de panel puede modificar los porcentajes. Más referencias o SNP cercanos no garantizan más precisión.'),
    ('O peso automático limita a influência das populações maiores dentro da fonte. Com 9, 4 e 5 pessoas, os pesos são 4, 4 e 4. Quem tem só uma pessoa continua com peso 1.',
     'Automatic weighting limits larger groups within each source. For 9, 4 and 5 people, the weights are 4, 4 and 4. A single person retains a weight of 1.',
     'La ponderación automática limita los grupos mayores dentro de cada fuente. Con 9, 4 y 5 personas los pesos son 4, 4 y 4. Una sola persona conserva un peso de 1.'),
    ('Os recortes usam pessoas reais. O peso ajusta a contribuição da população na frequência de alelos. Os percentuais continuam livres.',
     'Subsets contain actual individuals. Weight changes how much a population contributes to allele frequencies. Ancestry percentages remain unconstrained.',
     'Las submuestras contienen personas reales. El peso ajusta la contribución a las frecuencias alélicas. Los porcentajes siguen siendo libres.'),
    ('Esta população só está disponível no tamanho indicado.','This population is available only at the indicated size.','Esta población solo está disponible en el tamaño indicado.'),
    ('Soma das coortes da mesma população','Combined cohorts from the same population','Suma de cohortes de la misma población'),
    ('Piemonte','Piedmont','Piamonte'),('Emília','Emilia','Emilia'),('Sicília','Sicily','Sicilia'),
    ('Calábria','Calabria','Calabria'),('Campânia','Campania','Campania'),('Lombardia','Lombardy','Lombardía'),
    ('Tamanho de amostra indisponível para a população.','Unavailable sample size for this population.','Tamaño de muestra no disponible para la población.'),
    ('Peso fora da faixa de amostras disponíveis.','Weight exceeds the available sample range.','Peso fuera del intervalo de muestras disponibles.'),
    ('Espanha — adicionais','Spain — additional references','España — adicionales'),
    ('Galícia — adicionais','Galicia — additional references','Galicia — adicionales'),
    ('Castela e Leão — adicionais','Castile and León — additional references','Castilla y León — adicionales'),
    ('Extremadura — adicionais','Extremadura — additional references','Extremadura — adicionales'),
    ('Estes SNPs passam pelos filtros de alelos, cobertura, DNA antigo e espaçamento.','These SNPs pass allele, coverage, ancient DNA and spacing filters.','Estos SNP pasan los filtros de alelos, cobertura, ADN antiguo y distancia genética.')]:
    text(pt,en,es)

# Counts refer to the cohorts in the profile, before coverage filtering.
BR_PROFILES = dict(PROFILES, peninsular=text(
    'Ibérico Peninsular — 13 populações',
    'Peninsular Iberian — 13 populations',
    'Ibérico peninsular — 13 poblaciones'))
BR_DETAIL = dict(DETAIL, peninsular=text(
    'Compara Portugal e 12 populações da Espanha com o painel insular original.',
    'Compares Portugal and 12 populations from Spain with the original island panel.',
    'Compara Portugal y 12 poblaciones de España con el panel insular original.'),
    insular=text(
    'Compara sete ilhas canárias, Baleares e Menorca com Portugal e cinco grupos da Espanha. As Canárias entram nos SNPs com cobertura suficiente.',
    'Compares seven Canary Islands, the Balearic Islands and Menorca with Portugal and five groups from Spain. Canary samples contribute at covered sites.',
    'Compara siete islas Canarias, Baleares y Menorca con Portugal y cinco grupos de España. Canarias participa en los SNP con cobertura suficiente.'))
PORTUGAL_NOTE = text(
    'Portugal · 10 pessoas incluídas em Ibérico Peninsular nos SNPs com cobertura suficiente. O estudo identifica apenas o país.',
    'Portugal · 10 people contribute to Peninsular Iberian at sufficiently covered SNPs. The study identifies only the country.',
    'Portugal · 10 personas en Ibérico peninsular en los SNP con cobertura suficiente. El estudio solo identifica el país.')


def profile_detail(profile, sources):
    from perfis import PORTUGAL
    if profile == REGIONAL_TRIAL:
        return BR_DETAIL[REGIONAL_TRIAL]
    return (BR_DETAIL if sources and PORTUGAL in sources[0]['populations'] else DETAIL)[profile]


PORTUGAL_COVERAGE = text(
    'Portugal contribuiu em {v0} dos {v1} SNPs usados no cálculo.',
    'Portugal contributed to {v0} of the {v1} SNPs used in the estimate.',
    'Portugal contribuyó en {v0} de los {v1} SNP utilizados en el cálculo.')


BR_PROFILES[PORTUGAL_TRIAL] = text(
    'Experimental — Só Portugal na Península',
    'Experimental — Portugal only on the mainland',
    'Experimental — Solo Portugal en la península')
BR_DETAIL[PORTUGAL_TRIAL] = text(
    'A fonte Ibérico Peninsular usa apenas 10 pessoas de Portugal. As outras 11 fontes têm de 5 a 10 pessoas cada. O grupo insular continua separado. Só entram SNPs com cobertura em Portugal.',
    'Peninsular Iberian uses only 10 people from Portugal. The other 11 sources have 5 to 10 people each. The island group stays separate. Only SNPs covered in Portugal are used.',
    'Ibérico peninsular usa solo 10 personas de Portugal. Las otras 11 fuentes tienen de 5 a 10 personas cada una. El grupo insular sigue separado. Solo se usan SNP con cobertura en Portugal.')
TRIAL_BALANCE = text(
    'No modo automático, as populações de cada fonte recebem o mesmo peso inicial. Grupos da mesma população contam juntos. Os percentuais são estimados livremente.',
    'Automatic weighting assigns the same initial weight to each population within a source. Cohorts from the same population count together. Percentages are freely estimated.',
    'En el modo automático, las poblaciones de cada fuente reciben el mismo peso inicial. Los grupos de una misma población cuentan juntos. Los porcentajes se estiman libremente.')
TRIAL_LIMIT = text(
    'Este perfil não distingue Portugal da Espanha. Nos testes internos, a estimativa peninsular variou muito com a escolha das referências. Use o perfil para comparação.',
    'This profile cannot distinguish Portugal from Spain. Internal tests showed large changes in the mainland estimate across reference panels. Use this profile for comparison.',
    'Este perfil no distingue Portugal de España. En las pruebas internas, la estimación peninsular varió mucho según las referencias. Usa este perfil para comparar.')
TRIAL_AUDIT = text(
    'Em um teste interno com 10 participantes de Portugal, retiramos cada pessoa do painel antes de analisá-la. A mediana peninsular foi de 32,85% no experimental e 82,45% no Colonial padrão. Esses valores não medem a acurácia.',
    'In an internal test of 10 participants from Portugal, we excluded each person from the panel before analyzing their sample. Median mainland estimates were 32.85% for the trial and 82.45% for the default Colonial model. These values do not measure accuracy.',
    'En una prueba interna con 10 participantes de Portugal, excluimos a cada persona del panel antes de analizar su muestra. La mediana peninsular fue del 32,85% en el experimental y del 82,45% en el Colonial predeterminado. Estos valores no miden la exactitud.')
text('Núcleo sefardita reduzido','Reduced Sephardic panel','Núcleo sefardí reducido')
text('Referência peninsular única','Sole mainland reference','Única referencia peninsular')
TRIAL_COMPARE = text('Comparar painéis peninsulares','Compare mainland panels','Comparar paneles peninsulares')
TRIAL_RUN = text('Comparar nos mesmos SNPs','Compare on the same SNPs','Comparar con los mismos SNP')
TRIAL_COMPARE_NOTE = text(
    'A primeira estimativa usa só Portugal. A segunda inclui também a Espanha e mantém as demais fontes reduzidas. A terceira restaura o modelo colonial padrão. A comparação mede quanto os resultados variam com as referências.',
    'The first estimate uses Portugal alone. The second adds Spain and keeps the other sources reduced. The third restores the default colonial model. The comparison measures sensitivity to the reference choices.',
    'La primera estimación usa solo Portugal. La segunda añade España y mantiene reducidas las demás fuentes. La tercera recupera el modelo colonial predeterminado. La comparación mide la sensibilidad a las referencias.')
TRIAL_COLUMNS = [
    text('Só Portugal (%)','Portugal only (%)','Solo Portugal (%)'),
    text('Portugal e Espanha (%)','Portugal and Spain (%)','Portugal y España (%)'),
    text('Colonial padrão (%)','Colonial default (%)','Colonial predeterminado (%)')]
TRIAL_COMMON = text(
    'Os três cálculos usaram os mesmos {v0} SNPs. Com essa restrição, os percentuais podem mudar em relação ao relatório principal.',
    'All three estimates used the same {v0} SNPs. This restriction can change percentages compared with the main report.',
    'Los tres cálculos usaron los mismos {v0} SNP. Esta restricción puede cambiar los porcentajes respecto al informe principal.')
TRIAL_SHORT = text('Poucos SNPs em comum para comparar os painéis peninsulares.',
                   'Too few shared SNPs to compare mainland panels.',
                   'Hay pocos SNP en común para comparar los paneles peninsulares.')

BR_PROFILES[REGIONAL_TRIAL] = text(
    'Experimental — Base ibérica regional balanceada',
    'Experimental — Balanced regional Iberian panel',
    'Experimental — Base ibérica regional equilibrada')
BR_DETAIL[REGIONAL_TRIAL] = text(
    'Você pode editar fontes, quantidades e pesos em Modelos sem sair do perfil experimental. Ao analisar novamente, o índice usa as referências selecionadas.',
    'Edit sources, counts and weights under Models without leaving the experimental profile. Run the analysis again to update the index with the selected references.',
    'Puedes editar fuentes, cantidades y pesos en Modelos sin salir del perfil experimental. Vuelve a analizar para actualizar el índice con las referencias seleccionadas.')
REGIONAL_LIMIT = text(
    'Os nomes regionais são hipóteses do modelo. Norte, Centro e Sul usam Galícia, Extremadura e Andaluzia. Madeira usa Canárias. O índice sefardita compara Turquia e Bulgária com judeus do Marrocos.',
    'Regional names are model hypotheses. North, Central and South use Galicia, Extremadura and Andalusia. Madeira uses the Canary Islands. The Sephardic index compares Turkey and Bulgaria with Moroccan Jews.',
    'Los nombres regionales son hipótesis del modelo. Norte, Centro y Sur usan Galicia, Extremadura y Andalucía. Madeira usa Canarias. El índice sefardí compara Turquía y Bulgaria con judíos de Marruecos.')
REGIONAL_RESTORE = text('Restaurar modelo original','Restore original model','Restaurar modelo original')
REGIONAL_MIGRANTS = text(
    'Os grupos de imigração também podem ser ajustados em Balanceamento.',
    'Immigrant groups can also be adjusted under Balancing.',
    'Los grupos de inmigración también pueden ajustarse en Equilibrio.')
REGIONAL_BALANCE = text(
    'O índice regional continua ativo após a edição. Escolha a fonte e a população para alterar o número de pessoas ou o peso. O cálculo automático limita a contribuição judaica marroquina a 3 dentro da fonte sefardita.',
    'The regional index stays active after edits. Choose a source and population to adjust counts or weights. Automatic weighting caps the Moroccan Jewish contribution at 3 within the Sephardic source.',
    'El índice regional sigue activo tras la edición. Elige la fuente y la población para ajustar la cantidad o el peso. La ponderación automática limita la contribución judía marroquí a 3 dentro de la fuente sefardí.')
REGIONAL_WEIGHT = text(
    'Marrocos começa com 4 pessoas e peso 3. Turquia e Bulgária juntas começam com 4 pessoas e peso 4. Ajuste o peso de cada grupo em «Peso no grupo». Isso não altera a fonte Norte da África.',
    'Morocco starts with 4 people and weight 3. Turkey and Bulgaria together start with 4 people and weight 4. Adjust each group under “Weight within source”. The North African source is separate.',
    'Marruecos empieza con 4 personas y peso 3. Turquía y Bulgaria juntas empiezan con 4 personas y peso 4. Ajusta cada grupo en «Peso dentro de la fuente». La fuente norteafricana sigue separada.')
text('Turquia e Bálcãs','Turkey and the Balkans','Turquía y los Balcanes')
text('Índice de semelhança experimental','Experimental similarity index','Índice de semejanza experimental')
text('Norte de Portugal','Northern Portugal','Norte de Portugal')
text('Centro de Portugal','Central Portugal','Centro de Portugal')
text('Sul de Portugal','Southern Portugal','Sur de Portugal')
text('Sefardita ibérico','Iberian Sephardic','Sefardí ibérico')
text('Sefardita do Norte da África','North African Sephardic','Sefardí del norte de África')
