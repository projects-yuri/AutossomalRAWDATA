"""Localized names and purposes. Internal identifiers remain stable in saved files."""
import caribe as cb
from cone_sul import CONE_SUL_COLONIAL, CONE_SUL_MODERN, CONE_EXPANDED_NOTE
import turquia_caucaso as tc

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
    return (BR_DETAIL if sources and PORTUGAL in sources[0]['populations'] else DETAIL)[profile]


PORTUGAL_COVERAGE = text(
    'Portugal contribuiu em {v0} dos {v1} SNPs usados no cálculo.',
    'Portugal contributed to {v0} of the {v1} SNPs used in the estimate.',
    'Portugal contribuyó en {v0} de los {v1} SNP utilizados en el cálculo.')
