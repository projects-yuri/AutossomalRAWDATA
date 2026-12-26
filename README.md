# yAdmixture · Ancestralidade autossômica e haplogrupos

Desde a versão 1.40.0, o resultado inclui abaixo do nome, **em negrito no aplicativo, HTML e PNG**: **Paternal Haplogroup: XX — Maternal Haplogroup: XX**. As estimativas exploratórias vêm dos SNPs Y/MT medidos no mesmo RAW, de forma independente dos pesos autossômicos. A revisão trata pequenas discordâncias sem descartar automaticamente toda a linhagem, registra essas posições no JSON e preserva o ramo comum em empates. Marcadores Y com posição filogenética aproximada só podem apoiar o grupo amplo, nunca resolver subclados. Falta de suporte aparece como “Dados insuficientes” ou “Inconclusivo”. Consulte [método e referências de haplogrupos](referencias/haplogrupos/README.md). Genótipos individuais não são enviados a serviços externos.

Aplicativo Streamlit para análise exploratória de RAW autossômico, com referências incluídas e relatório em tema escuro, faixas coloridas por ancestralidade e percentuais à direita.

## Brasil · Base ibérica regional balanceada · v1.52.0

Em **Brasil**, escolha **Colonial — Base ibérica** ou **Moderno — Base ibérica
ampla e imigração reduzida**. Em **Perfil de referências**, selecione
**Experimental — Base ibérica regional balanceada**. Os perfis padrão preservam
as seleções anteriores. Na linha de comando use `--perfil iberian_regional`.

### Editar o perfil experimental

1. Em **Modelos → Balanceamento**, selecione **Judeus Sefarditas** e escolha
   uma das coortes de **Sefardita do Norte da África**. O controle **Peso no
   grupo** vale para as duas coortes marroquinas juntas. A seleção inicial
   mantém quatro pessoas e reduz o peso automático de 4 para 3. Turquia e
   Bulgária continuam com quatro pessoas e peso 4. A fonte geral de Norte
   da África mantém os pesos anteriores.
2. Ajuste amostras em **Pessoas selecionadas** ou altere a composição em
   **Fontes do modelo**. O perfil continua experimental. Clique em **Analisar
   DNA** para recalcular o índice com as referências disponíveis. O peso da
   fonte influencia o ajuste e não predetermina a ordem ou os percentuais.
3. **Restaurar balanceamento** apaga os pesos manuais e mantém os recortes.
   **Restaurar modelo original** desfaz também as mudanças de composição.
   Para reutilizar as edições, salve **Baixar meu modelo JSON** em
   **Configuração avançada**. A importação recupera o modelo de origem, o
   índice experimental, as fontes, os recortes e os pesos.

### Como interpretar o índice experimental

O índice compara as amostras da última coluna sobre SNPs em comum, com igual
número de alelos por marcador dentro de cada comparação. Os nomes portugueses
são hipóteses geográficas. Não há dados portugueses com subdivisão regional
para validar correspondências ou identificar a origem de um antepassado.

| Fonte | Hipótese no índice | Amostras que o cálculo compara |
|---|---|---|
| Ibérico Peninsular | Norte de Portugal | Galícia (5) |
| Ibérico Peninsular | Centro de Portugal | Extremadura espanhola (5) |
| Ibérico Peninsular | Sul de Portugal | Andaluzia (4) |
| Ibérico Insular | Madeira, por proximidade geográfica | Canárias (2) |
| Ibérico Insular | Baleares e Menorca, separadamente | Baleares (4) e Menorca (3) |
| Judeus sefarditas | Ibérico, aproximação pela diáspora | Turquia (2) e Bulgária (2), juntas |
| Judeus sefarditas | Norte da África | Duas coortes judaicas de Marrocos (2 + 2) |

As 10 pessoas de Portugal entram no ajuste peninsular nos SNPs disponíveis.
O estudo só identifica o país, então elas ficam fora da classificação
regional. A distribuição automática atribui o mesmo peso inicial (4) à
Galícia, Extremadura, Andaluzia e Portugal. A falta de dados portugueses
em um SNP não exclui as referências espanholas com cobertura suficiente.
Os percentuais continuam livres. Os nomes exibidos não alteram os cálculos.

A [relação entre Galícia e norte de Portugal](https://doi.org/10.1038/s41598-019-44121-6)
tem apoio em estudos populacionais. A Extremadura faz fronteira com a Beira
Baixa, e a Andaluzia com o Algarve. A [localização da Madeira](https://cultura.madeira.gov.pt/onde-estamos)
motivou a associação às Canárias. Não há base neste painel para determinar
qual arquipélago é geneticamente mais próximo. Não foram atribuídas amostras
das Baleares ou de Menorca aos Açores.

[Kopelman et al.](https://doi.org/10.1038/s41431-019-0542-y) descrevem três
participantes judeus da Península. Não obtivemos seus genótipos para este
painel. As [amostras medievais de Tàrrega](https://doi.org/10.3390/genes17030358)
usam chamadas pseudo-haploides de DNA antigo e ficaram fora da comparação
moderna. Os dois grupos sefarditas de quatro pessoas são aproximações.
O relatório usa nomes curtos sob **Índice de semelhança experimental**.
O editor e o JSON identificam as populações de referência. O índice omite
a classificação quando faltam SNPs em comum ou suporte estatístico.

### Composição e carregamento

O Colonial soma 118 pessoas em 12 fontes. O Moderno acrescenta Alemanha e
Europa Central (8), Itália (7) e grupos eslavos (4), totalizando 137 pessoas
em 15 fontes. As demais populações mantêm os recortes da v1.50.0. Frequências
amazônicas complementares ficam fora dessas contagens. **Modelos →
Balanceamento** mostra amostras e pesos. Os totais mudam com a edição.

A página inicial carrega o motor numérico somente ao iniciar uma análise.
O catálogo passa a diferenciar opções com nome e tamanho iguais para evitar
substituições durante a atualização da tela. O aplicativo recupera seleções
incompatíveis de abas antigas. Testes de referência e interface podem ser
executados com `python -m pytest -q tests/test_regional_trial.py tests/test_selecao.py`.

## Brasil Colonial com Portugal como única referência peninsular · v1.50.0

O perfil **Experimental — Só Portugal na Península** foi arquivado na v1.51.0.
Ele permanece acessível por importação do JSON salvo ou pela linha de comando.
O Colonial padrão continua disponível com a seleção original. O experimental
usa os 10 participantes de Portugal do GSE129663 e exige cobertura portuguesa
em cada SNP usado no ajuste. A fonte insular continua separada. Sem um grupo
espanhol na fonte peninsular, o perfil não distingue as duas origens.

| Fonte | Colonial padrão | Experimental |
|---|---:|---:|
| Ibérico Peninsular | 200 | 10 |
| Ibérico Insular | 9 | 9 |
| Judeus asquenazes | 8 | 8 |
| Golfo da Guiné | 34 | 9 |
| Senegâmbia e mandingas | 8 | 8 |
| Bantos ocidentais | 40 | 10 |
| Bantos orientais | 14 | 9 |
| Caçadores-coletores da África Central | 10 | 10 |
| Caçadores-coletores da África Austral | 5 | 5 |
| Indígenas americanos | 20 | 8 |
| Norte da África | 16 | 10 |
| Judeus sefarditas | 20 | 10 |
| **Total de pessoas genotipadas** | **384** | **106** |

As outras 11 fontes conservam todas as populações. As seis frequências
amazônicas complementares continuam separadas das contagens da tabela.
Por padrão, cada população da mesma fonte recebe o peso da menor população
da fonte, inclusive quando há um único indivíduo. O cálculo agrupa coortes
da mesma população e considera a cobertura de cada SNP. Os percentuais são
estimados livremente. Veja os pesos em **Modelos → Balanceamento**.

### Comparação nos mesmos SNPs

Depois de analisar o arquivo, abra **Comparações de referência → Comparar
painéis peninsulares → Comparar nos mesmos SNPs**. O aplicativo seleciona
os SNPs comuns antes do filtro de espaçamento e confere se os três ajustes
usaram os mesmos marcadores. O relatório principal permanece intacto.

No teste interno, cada participante de Portugal foi retirado das referências
dos três cenários antes de ser analisado. Os outros nove ficaram no painel
português. As dez rodadas usaram entre 11.013 e 11.019 SNPs cada.

| Cenário | Mediana peninsular | Mediana da soma peninsular e insular |
|---|---:|---:|
| Só Portugal, demais fontes reduzidas | 32,85% | 56,54% |
| Portugal e Espanha, mesmas fontes reduzidas | 85,73% | 90,03% |
| Colonial padrão | 82,45% | 88,17% |

A troca da referência peninsular alterou bastante as estimativas mesmo
mantendo as outras fontes iguais. A coorte é pequena, vem de um único estudo
e não tem percentuais de ancestralidade conhecidos. As medianas medem a
sensibilidade à escolha das referências. A acurácia em brasileiros continua
sem validação. Recomendamos o Colonial padrão para a análise principal.

### Reprodução

Para reconstruir os quatro recortes adicionais após `build_sample_sizes.py`,
use o [arquivo PLINK de E-MTAB-8450](https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/450/E-MTAB-8450/Files/plinkformat.gzip)
e uma pasta com os arquivos SOFT de [GSE21478](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21478)
de `GSM536658.soft` a `GSM536663.soft`. O script confere a integridade dos
arquivos e reproduz as contagens completas antes de selecionar os recortes.
O teste interno usa a matriz e o manifesto descritos na seção seguinte.

```sh
python scripts/build_colonial_sizes.py CAMINHO/plinkformat.gzip CAMINHO/GEO_SOFT
python scripts/audit_portugal_trial.py GSE129663_series_matrix.txt.gz human660w-quad_v1_h.csv
python -m pytest -q tests/test_colonial_trial.py
```

## Portugal nos modelos Brasil · v1.49.0

A fonte **Ibérico Peninsular** reúne as populações espanholas já presentes
e **10 participantes modernos de Portugal** em todos os seis modelos Brasil.
O estudo de [Tamm et al. (2019)](https://doi.org/10.1038/s41598-019-49901-8)
incluiu esses participantes como grupo de comparação em uma pesquisa sobre a
Córsega. A seleção usa exclusivamente as dez colunas em que a região
geográfica informada no [GEO GSE129663](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129663)
é Portugal. Não há subdivisão geográfica portuguesa nesta coorte.

| Perfil no Brasil | Referências peninsulares selecionadas | Populações portuguesas |
|---|---:|---|
| Padrão ou Itália, modelo de imigração europeia ampla | 38 | Portugal (10 pessoas) |
| Padrão ou Itália, demais modelos | 200 | Portugal (10 pessoas) |
| Ibérico Peninsular | 61 | Portugal (10 pessoas) |
| Ibérico Insular | 33 | Portugal (10 pessoas) |

O peso automático é calculado por população. Em **Modelos → Balanceamento**,
escolha **Ibérico Peninsular → Portugal** para ver ou alterar o peso das
dez pessoas. O painel usa as contagens agregadas da coorte inteira.
Os demais modelos regionais mantêm as seleções anteriores.

Dos 28.228 SNPs do painel, 14.162 tinham o mesmo rsID na matriz.
A harmonização verificou também cromossomo, posição, pares de alelos e
orientação em GRCh37. Foram descartadas 24 sondas de intensidade,
7 incompatibilidades de alelos e 9 loci com menos de 8 pessoas medidas.
Os **14.122 SNPs** retidos abrangem os 22 autossomos. A referência só
contribui onde há cobertura suficiente, sem eliminar SNPs de outros grupos.
O relatório na tela informa a cobertura efetiva para o arquivo analisado.
Os detalhes por população ficam em `qc.reference_metrics` no JSON.

O índice compara Portugal às 11 regiões espanholas pelo mesmo conjunto de
SNPs e com o mesmo número de alelos por locus, calculando a média sobre as
possíveis subamostras. Se a cobertura conjunta com Portugal for insuficiente,
o índice mantém a comparação espanhola quando houver suporte. A posição no
índice expressa afinidade relativa entre os grupos comparados. O relatório
continua mostrando um único percentual peninsular. Dez pessoas não cobrem
toda a diversidade do país e não permitem inferir uma região de origem.

Para reproduzir as contagens, baixe a
[matriz do GEO](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE129nnn/GSE129663/matrix/GSE129663_series_matrix.txt.gz)
e o [manifesto CSV Human660W-Quad v1 H da Illumina](https://support.illumina.com/downloads/human660w-quad_v10_product_files.html).
Na raiz do projeto execute

```sh
python scripts/build_portugal.py GSE129663_series_matrix.txt.gz human660w-quad_v1_h.csv
python -m pytest -q tests/test_portugal.py
```

O arquivo `referencias/portugal_counts.json` contém contagens de alelos e de
pessoas com chamada por locus, dados de procedência e controles de integridade.
O campo `source_bed_sha256` identifica o painel receptor. A matriz portuguesa
vem do GEO. Não são publicados genótipos individuais nessa extensão.
Consulte os [termos do GEO](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
e cite o estudo original ao reutilizar os dados.

## Mais SNPs e balanceamento das populações · v1.48.0

O aplicativo mantém 13 modelos regionais. Cada modelo mostra sua finalidade
em português, inglês ou espanhol. Os identificadores anteriores continuam
válidos em arquivos JSON e na linha de comando.

| Região | Como escolher |
|---|---|
| Brasil | O modelo colonial compara a base ibérica, africana, indígena e judaica. As três opções modernas distinguem imigração ampla, base ibérica ampla com imigração reduzida e inclusão da França. As duas comparações usam grupos imigrantes menores ou reduzem apenas as referências judaicas da base colonial. |
| Cone Sul | Colonial inclui Chile, Argentina e Uruguai pré-coloniais. Moderno acrescenta referências europeias e asquenazes. |
| Caribe | Colonial e Moderno abrangem seis grupos indígenas caribenhos. Dominicano e Criollo usam as cinco referências indígenas da atual República Dominicana. |
| Turquia e Cáucaso | O painel moderno mantém suas localidades e permite balancear os grupos dentro de cada fonte. |

### Perfil de referências

Os 12 modelos latino-americanos compartilham quatro perfis. Com os dois
experimentais regionais e o modelo da Turquia e do Cáucaso, há 51 combinações
no menu. O perfil padrão usa todas as
pessoas da seleção original. Os demais permitem comparar hipóteses.

| Perfil | Pessoas selecionadas antes dos filtros por SNP |
|---|---|
| Padrão do modelo | Mantém a composição regional da v1.47.0. |
| Ibérico Peninsular | 61 pessoas de 13 populações no Brasil ou 51 de 12 nas demais regiões latino-americanas. Mantém o grupo insular do modelo, com 9, 11 ou 15 pessoas. |
| Ibérico Insular | 35 insulares e 33 peninsulares no Brasil ou 23 peninsulares nas demais regiões latino-americanas. Quatro pessoas de cada uma das sete ilhas canárias entram apenas nos SNPs com cobertura suficiente. Baleares e Menorca fornecem o núcleo obrigatório. |
| Itália | 23 pessoas de Piemonte, Lombardia, Emília, Campânia, Calábria e Sicília. Cria ou substitui a fonte italiana, sem duplicá-la. |

A escolha do perfil pode mudar consideravelmente a distribuição dos percentuais.
Escolha com base na pergunta de pesquisa. A comparação entre perfis mede
sensibilidade e não confirma a origem ou a geração de um antepassado.

### Modelos → Balanceamento

1. Escolha uma fonte e confira as colunas de pessoas disponíveis, pessoas
   selecionadas, peso automático e peso aplicado.
2. Para mudar a contagem física, escolha a população e o número de pessoas
   selecionadas. Há 226 recortes pré-calculados de 86 populações. Onde só há
   uma contagem disponível, o tamanho fica fixo.
3. Para mudar a contribuição à frequência de alelos, escolha o peso da
   população. O valor máximo é o número de pessoas selecionadas. A opção
   proporcional usa o tamanho selecionado de cada população. A restauração
   dos pesos mantém os recortes físicos. Carregar modelo restaura a composição
   original do modelo regional.
4. Salve o JSON em Configuração avançada para reutilizar os ajustes em outra
   sessão. A escolha de outro modelo ou perfil carrega uma nova configuração.

O algoritmo agrupa coortes da mesma população quando essa equivalência
está mapeada. Para cada fonte, a regra automática usa como teto o tamanho
da menor população, com piso de dois para o teto. Uma pessoa mantém peso um.
Os tamanhos 9, 4 e 5 recebem pesos 4, 4 e 4. Cada coorte contribui com
suas contagens de alelos observados multiplicadas pela razão entre o peso e
o tamanho selecionado da população. Uma chamada ausente contribui zero.
Amostras pseudo-haploides contam uma vez. As frequências amazônicas
publicadas continuam como complementos com o peso documentado anteriormente.

As verificações de cobertura e os tamanhos no índice de semelhança usam
pessoas reais. Os pesos só alteram as frequências dentro de cada fonte.
O HMM continua estimando livremente as proporções. O ZIP do resultado
inclui `balanceamento.csv` e os parâmetros completos em `modelo.json`.

### Seleção de SNPs

A base permanece em 28.228 posições autossômicas. O espaçamento padrão
passou de 0,020 para 0,005 cM nas quatro regiões. O filtro de cobertura
obrigatória continua em 80%. A tela mostra as contagens compatíveis,
com cobertura e efetivamente usadas. Um JSON com espaçamento explícito
mantém o valor escolhido. O número de SNPs varia conforme o RAW.

No Cone Sul, as transversões têm prioridade. Somente o painel completo
permite adicionar transições com as dez chamadas do Chile e da Argentina.
O Uruguai continua suplementar. O Caribe preserva o filtro de 90% nas seis
ilhas e exige as cinco chamadas no grupo dominicano. Para uma comparação
conservadora, o campo `snp_mode` do modelo JSON aceita `transversions`.
O DNA antigo está sujeito a danos e SNPs próximos podem estar correlacionados.
Mais SNPs não equivalem ao mesmo aumento de informação independente.

### Reprodução dos recortes

Execute `python scripts/build_sample_sizes.py CAMINHO/ho_merged_plink CAMINHO/arquivo.janno.txt CAMINHO/canarias2018.zip`.
A rotina confere os arquivos originais, as contagens de cada grupo e a ordem
dos alelos. A seleção prioriza a cobertura no painel, com desempate por
hash estável. O armazenamento contém contagens agregadas. A seleção não
consulta o RAW analisado. Execute `python -m pytest -q tests` para verificar
a implementação. Na linha de comando, `--perfil` aceita `base`, `peninsular`,
`insular` e `italy`. O Brasil Colonial também aceita `--perfil portugal_only`.
A opção `--modelo-json` permite reproduzir ajustes manuais.

## Histórico de versões

### Brasil, Cone Sul e Caribe · v1.47.0

Os 12 modelos usam **Ibérico Peninsular** e **Ibérico Insular**. Em inglês,
os títulos são **Peninsular Iberian** e **Insular Iberian**. A seleção
peninsular inclui as referências disponíveis da Galícia, Extremadura e
Castela e Leão que faltavam em cada modelo. Não há estimativa separada
para Portugal. O modelo da Turquia e do Cáucaso permanece igual.

| Referências peninsulares | v1.46 | v1.47 |
|---|---:|---:|
| Brasil com imigrantes recentes | 20 | 28 |
| Demais modelos do Brasil | 189 | 190 |
| Cone Sul, Caribe Colonial, Caribe Moderno e Dominicano | 18 | 37 |
| Dominicano Criollo | 27 | 46 |

Os cinco painéis brasileiros maiores já continham as coortes galegas e
estremenhas. Uma pessoa adicional de Castela e Leão consta em dois ensaios
com rótulos antigos Basque.HO e Basque.DG. A seleção usa o grupo Spanish e
a localidade Castilla y León dos metadados AADR v66. Apenas o ensaio HO
entra, com bloqueio da coorte de origem no mesmo modelo. Para reproduzir,
execute `python scripts/build_peninsular.py CAMINHO/ho_merged_plink CAMINHO/arquivo.janno.txt`.
O script confere a identidade comum aos ensaios, a concordância dos alelos
e as contagens de origem. Os demais acréscimos vêm do painel existente.

O Caribe usa automaticamente a cobertura ampliada. O seletor de marcadores
saiu da tela. Importações com modo explícito continuam a respeitá-lo.
Os modelos salvos na v1.46 sem edições recebem a atualização ao importar.
A configuração personalizada preserva a seleção de referências.

Nos dois modelos dominicanos o índice compara El Hierro, Fuerteventura,
Gran Canaria, La Gomera, La Palma, Lanzarote e Tenerife separadamente,
além de Baleares e Menorca. O relatório resume até três posições e a
tabela completa mostra as nove populações. Uma ilha com **n=1** tem
uma única pessoa. Sua posição é exploratória. O cálculo iguala a quantidade
de alelos comparados e exige 200 SNPs comuns e 50 SNPs efetivos.
Maior detalhe geográfico não garante maior precisão.

### Caríbe · Dominicano - Descendente de Ibéricos Recentes (Criollo) · v1.46.0

Em **Analisar DNA → Regiões / Países → Caríbe**, escolha o modelo **Criollo**.
O Dominicano anterior continua disponível. A expressão “ibéricos recentes”
descreve o cenário de comparação. O modelo não identifica a geração de um
antepassado nem usa resultados comerciais como percentuais de destino.

| Fonte | Dominicano | Criollo |
|---|---:|---:|
| Ibérico Peninsular | 18 | 27 |
| Canárias | 11 | 7 |
| Baleares e Menorca | 4 | 4 |
| Golfo da Guiné | 13 | 9 |
| Senegâmbia e Mandingas | 3 | 2 |
| Bantos Ocidentais | 7 | 7 |
| Bantos Orientais | 4 | 3 |
| Indígenas dominicanos pré-colombianos | 5 | 5 |
| Norte da África | 2 | 2 |
| Judeus Sefarditas | 1 | 1 |

A fonte peninsular ganha quatro referências da Cantábria e cinco de Castela
e Leão. A insular mantém uma pessoa por ilha canária e duas de cada grupo
balear. O índice compara as sete pessoas das Canárias em conjunto com
Baleares e Menorca. O percentual insular reúne os três grupos.
As referências subsaarianas passam de 27 para 21 com duas pessoas por
grupo entre iorubás, esan, mandingas e bantos do Quênia. As demais
populações permanecem. O tamanho da amostra não fixa o percentual estimado.

### Norte da África e Ásia Ocidental

Os quatro modelos caribenhos exibem **Norte da África** e **Judeus Sefarditas**
na mesma seção, cada um com seu percentual, respeitando a regra de traços.
A mudança de título não acrescenta uma população ao cálculo.
Nos dois modelos dominicanos, o ajuste mantém uma pessoa de Marrocos e
uma da Argélia. O índice de semelhança exclui essas duas pessoas dos
grupos de comparação. Sobram três referências marroquinas e duas argelinas.
O índice compara posições comuns com a mesma quantidade de alelos e exige
suporte suficiente. A ordem pode mudar com a cobertura e com o modo de SNPs.
Nos demais modelos com Norte da África, o índice preserva as populações
existentes e compara os grupos elegíveis com a mesma quantidade de alelos.

### Reconstrução das referências

Execute `python scripts/build_criollo.py CAMINHO/ho_merged_plink CAMINHO/canarias2018.zip`
com os mesmos arquivos do Dominicano. A rotina confere os arquivos e a
seleção de cada população original antes de gravar `referencias/criollo_counts.json`.
A ordem de seleção vem das coortes anteriores e independe do kit analisado.

## Caríbe · Dominicano · v1.45.1

Em **Analisar DNA → Regiões / Países → Caríbe → Modelo pronto**, escolha
**Dominicano**. Em inglês, o caminho é **Caribbean → Dominican**.
Os onze modelos anteriores mantêm suas referências.

| Fonte | Referências selecionadas |
|---|---|
| Ibérico Peninsular | As mesmas 18 do Colonial |
| Ibérico Insular | 15 no total, com Canárias (11), Baleares (2) e Menorca (2) |
| Golfo da Guiné | 13 |
| Senegâmbia e Mandingas | 3 |
| Bantos Ocidentais | 7 |
| Bantos Orientais | 4 |
| Indígenas dominicanos pré-colombianos | 5 da atual República Dominicana, anteriores a 1492 |
| Norte da África | Marrocos (1) e Argélia (1) |
| Judeus Sefarditas | 1 referência sefardita, sem indicação geográfica no relatório |

O modelo deriva do Colonial. Foram removidas as duas fontes de caçadores-coletores
africanos. O componente indígena só usa as cinco referências dominicanas
já selecionadas no Caribe. O ajuste considera um alelo por pessoa e posição
nesse grupo. O modo ampliado aceita transições somente se as cinco pessoas
tiverem chamada. O modo conservador mantém apenas transversões.

### Cobertura insular

O modelo usa 15 pessoas distintas das nove populações insulares originais.

| Pessoas por população | Populações | Total |
|---|---|---:|
| 2 | Baleares, Menorca, Gran Canaria, La Gomera, Lanzarote e Tenerife | 12 |
| 1 | El Hierro, Fuerteventura e La Palma | 3 |

Cada população conserva ao menos uma pessoa. As quatro maiores coortes
canárias recebem uma segunda vaga. Baleares e Menorca têm duas vagas cada
e sustentam a cobertura nos marcadores ausentes das Canárias. As ilhas
canárias entram onde há cobertura suficiente. As nove populações participam
do ajuste. A classificação de semelhança exige pelo menos duas pessoas
por população e compara os grupos elegíveis com a mesma quantidade de
alelos em posições comuns.

Para reconstruir a seleção, execute
`python scripts/build_dominican_islands.py CAMINHO/ho_merged_plink CAMINHO/canarias2018.zip`.
O script confere os arquivos originais e reproduz as contagens de cada
população antes de selecionar os indivíduos com maior cobertura no painel.
Empates seguem uma ordem fixa por identificador. A seleção independe do
RAW e dos percentuais. O modelo padrão da v1.45.0 migra ao ser importado.
As seleções de fontes personalizadas são preservadas.

| Simulação com todas as posições do painel | SNPs aproveitados | Com contribuição canária |
|---|---:|---:|
| Ampliado | 9.786 | 1.873 |
| Conservador | 2.029 | 432 |

A interface e o campo `qc.canary_snps` do JSON mostram quantos marcadores
receberam contribuição de pelo menos uma coorte canária. A contagem depende
do RAW. A simulação verifica o processamento e não mede a precisão das estimativas.

### Norte da África e diáspora judaica

A seleção usa a primeira referência da ordem determinística de cada grupo
original, sem consultar o RAW ou o resultado. O arquivo `scripts/build_caribe.py`
reconstrói também `referencias/dominicano_counts.json` a partir dos arquivos
de referência indicados abaixo. Cada coluna com uma pessoa representa suas
contagens de alelos. Nenhum kit de usuário entra na seleção. O controle
sefardita por BIC continua ativo. Os grupos pequenos geram maior incerteza.
A partir da v1.46, o índice usa os grupos adicionais descritos acima.

## Caríbe · Colonial e Moderno · v1.44.0

Em **Analisar DNA → Regiões / Países → Caríbe**, selecione a versão
colonial ou moderna. O menu em inglês usa **Caribbean** e o espanhol usa
**Caribe**. As configurações do Brasil, Cone Sul e Turquia e Cáucaso foram
preservadas.

| Configuração | Fontes | Pessoas no painel | SNPs na v1.43 | Conservador v1.44 | Ampliado v1.44 |
|---|---:|---:|---:|---:|---:|
| Colonial Padrão | 11 | 94 | 1.619 | 1.612 | 7.735 |
| Moderno (Imigrantes Controlados) | 14 | 108 | 562 | 560 | 2.832 |

A tabela usa um kit simulado com chamadas nos 28.228 marcadores do painel e
os filtros padrão. O total real depende dos SNPs medidos pelo teste e da
cobertura das referências. A ampliação aproveita mais posições já disponíveis.
Nenhum genótipo ausente é imputado.

O modelo colonial aproveita mais marcadores. Os dois modelos mantêm a
separação peninsular e insular da Ibéria e as seis fontes subsaarianas do
Cone Sul. O moderno acrescenta as referências italianas (4), alemãs (4)
e eslavas (6). A menor interseção da referência alemã com os demais
painéis reduz a cobertura.

### Norte da África

A fonte reúne quatro referências marroquinas como base. As três mozabitas
e as três argelinas entram conforme a cobertura de cada posição. O índice
compara os grupos elegíveis em marcadores comuns com a mesma quantidade
de alelos por posição. As referências sefarditas permanecem separadas.
A importação dos dois modelos padrão da v1.43.0 acrescenta a nova fonte.
Listas de fontes personalizadas são preservadas.

### Marcadores do Caribe

- **Ampliado · experimental** é o padrão. Mantém as transversões selecionadas
  pelo modo conservador. Nos espaços disponíveis, admite transições A↔G e
  C↔T observadas em pelo menos 21 das 23 referências indígenas. A cobertura
  mínima é de 90% ou o limite configurado pelo usuário, se for maior.
- **Conservador · só transversões** permite comparar a mesma composição
  sem as transições, mais sensíveis a [danos no DNA antigo](https://pmc.ncbi.nlm.nih.gov/articles/PMC4275898/).

Ambos mantêm os filtros de cobertura das demais fontes e de distância
genética entre marcadores. Nos modelos Colonial e Moderno, o modo ampliado exige o conjunto indígena
completo das seis ilhas, sem outros grupos antigos. O arquivo `modelo.json`
registra `snp_mode` como `expanded` ou `transversions`. O campo `qc` de
`resultado.json` registra a contagem de cada tipo e a assinatura dos
marcadores conservadores. Mais SNPs não garantem maior precisão.

### Índice indígena

| Localização das referências | Pessoas | Recorte |
|---|---:|---|
| Cuba | 5 | Pré-cerâmico |
| República Dominicana | 5 | Cerâmico |
| Porto Rico | 5 | Cerâmico |
| Bahamas | 4 | Cerâmico |
| Santa Lúcia | 2 | Cerâmico |
| Curaçao | 2 | Cerâmico |

As 23 pessoas entram em uma única fonte **Indígenas do Caribe**. O índice
compara localizações arqueológicas. Ele não identifica povos específicos
nem distingue a nacionalidade dos antepassados. A amostragem de Cuba
representa um período diferente das demais.

As coortes vêm do conjunto PLINK existente e dos metadados AADR v66 HO.
O recorte exige intervalo de datação terminado antes de 1492, avaliação
Pass, ausência de alertas e de parentesco registrado, chamadas
pseudo-haploides e cobertura mínima de 70% nas transversões. A seleção
retém até cinco pessoas por localização em ordem decrescente de cobertura,
com desempate por identificador. A análise conta um alelo por genótipo
antigo observado. O arquivo de reconstrução verifica as entradas e exclui
duplicações. O pacote contém somente contagens agregadas das novas coortes.

O índice usa os mesmos SNPs em todos os grupos elegíveis e iguala o
número de alelos comparados por marcador pelo procedimento descrito na
seção Turquia e Cáucaso. O relatório exibe até três referências. A aba
**Comparações de referência** e o arquivo **similaridade.csv** mostram
as seis, com a contagem de primeiras posições ao retirar um cromossomo
por vez. O índice pode ficar sem classificação por baixa cobertura ou
suporte efetivo insuficiente. Os mínimos são dois grupos de duas ou mais
pessoas, 200 SNPs compartilhados e suporte efetivo de 50 SNPs.

### Controle sefardita

Em ambas as versões, a única fonte judaica usa duas das quatro referências
judaicas da Turquia do modelo colonial do Cone Sul, na mesma ordem de
seleção determinística. É uma aproximação sefardita. Os modelos excluem
referências asquenazes e referências judaicas norte-africanas. A ausência de uma fonte pode redistribuir afinidades
entre as restantes. Reduzir a amostra não garante menor percentual.

O controle repete o ajuste sem a fonte sefardita, preservando os SNPs,
as distâncias genéticas e as demais frequências. A diferença de BIC
(reduzido menos completo) é duas vezes o ganho de log-verossimilhança
menos o logaritmo natural do número de SNPs. Há um peso livre adicional.
O diagnóstico é exploratório, pois o número de SNPs não representa
necessariamente o número de observações independentes e os pesos têm
limites. Não se trata de probabilidade de origem ou teste de identidade.

Um valor não positivo gera **Sinal sefardita incerto** quando o componente
aparece no relatório. Se o controle não convergir de forma consistente,
ele é marcado como inconclusivo. O painel conserva todos os pesos originais.
O JSON registra a comparação em `qc.sephardic_control`.

Os testes sintéticos verificam a seleção de marcadores e o funcionamento
do controle. A acurácia com pessoas reais ainda precisa de validação
independente.

### Reprodutibilidade

Os estudos de origem estão registrados nos metadados de cada coorte em
`referencias/caribe_counts.json`. Para reconstruir o arquivo a partir de
cópias autorizadas dos originais, use
`python scripts/build_caribe.py CAMINHO/ho_merged_plink CAMINHO/metadados.janno.txt`.
O aplicativo usa a extensão já incluída e dispensa os dados individuais.

## Turquia e Cáucaso · v1.42.0

Em **Analisar DNA → Regiões / Países → Turquia e Cáucaso**, escolha
**Turquia e Cáucaso — Referências modernas**. O painel inclui 189 pessoas
distintas em 25 grupos. Os seis modelos do Brasil e os dois do Cone Sul
mantêm as respectivas receitas da versão 1.41.0.

| Fonte geográfica ou populacional | Referências modernas | Total |
|---|---|---:|
| Turquia | Aydın (7), Balıkesir (5), Istambul (10), Kayseri (10), Adana (7), Trabzon (9) | 48 |
| Armênia | Erevã, distrito de Shengavit (10), assírios de Arzni (4), yazidis de Armavir e Aragatsotn em conjunto (8) | 22 |
| Geórgia | Zugdidi, Mingrélia (10) e Tbilisi (2) | 12 |
| Azerbaijão | Agjabedi (9) e Baku (3) | 12 |
| Cáucaso do Norte | Circassianos (9), Ossétia do Norte (6) e Inguchétia (10) | 25 |
| Daguestão | Ávaros (8), darguines (8) e tabassaranos (10) | 26 |
| Curdos | Adigueia (8) | 8 |
| Irã | Irã Central (5) e Mazandarão (10) | 15 |
| Grécia e Chipre | Tessalônica (13) e Nicósia (5) | 18 |
| Líbano | Seleção fixa de 3 entre 8 de Lebanese.HO, sem reposição, semente 1420 | 3 |

Os nomes identificam a amostragem. As comunidades de Arzni e de Armavir e
Aragatsotn têm identidades próprias. O grupo do Daguestão foi separado
das demais referências do Cáucaso do Norte para evitar sobreposição.
A seleção libanesa independe do kit e não estabelece um teto percentual.
Uma amostra pequena pode tornar o ajuste mais instável. Nenhuma dessas
comparações permite confirmar identidade étnica, nacionalidade ou genealogia.

### Índice de semelhança

O HMM usa as contagens de todos os indivíduos selecionados. Para o índice
regional, a cada SNP compartilhado, a comparação considera o mesmo número
de alelos em todas as localidades elegíveis da fonte. Esse número é o menor
total observado entre elas naquele SNP. A média da log-verossimilhança
preditiva é calculada sobre todas as contagens possíveis de uma seleção
sem reposição, ponderadas pela distribuição hipergeométrica. Assim, o
índice não depende de uma única seleção aleatória. O procedimento não
elimina diferenças de representatividade, parentesco distante ou plataforma.

O relatório exibe até três nomes por fonte. **Comparações de referência**
e o arquivo **similaridade.csv** no ZIP da análise mostram a lista completa.
A coluna **Em primeiro** conta quantas vezes cada referência lidera após
omitir a contribuição de um cromossomo por vez, mantendo os parâmetros do
HMM fixos. Empates podem contar para mais de uma referência. Trata-se de
uma verificação de sensibilidade, sem interpretação de probabilidade.
O índice exige pelo menos duas pessoas por grupo elegível, dois grupos,
200 SNPs em comum e suporte efetivo de 50 SNPs. Grupos únicos aparecem
em cinza, sem classificação.

### Auditoria e execução local

A extensão usa o PLINK original do projeto e os metadados AADR v66 HO.
O script verifica os arquivos, os alelos e a ordem dos marcadores, filtra
registros modernos diploides com avaliação Pass e sem parentesco registrado,
confere a identidade dos participantes para evitar duplicação e reproduz
as contagens das três coortes já instaladas. Adana usa apenas registros
com essa localidade em Turkish_West.HO. As contagens agregadas das outras
22 coortes ficam em `referencias/turquia_caucaso_counts.json`. O aplicativo
não precisa dos arquivos individuais. A reconstrução opcional requer
acesso autorizado aos originais e usa
`python scripts/build_turquia_caucaso.py CAMINHO/ho_merged_plink CAMINHO/metadados.janno.txt`.

Para executar com Python 3.12 na pasta do projeto, use
`python -m pip install -r requirements.txt` e depois
`python -m streamlit run app.py`. O limite do RAW individual é 64 MB antes
e depois da descompactação. A análise autossômica exige GRCh37. O kit de
teste e os resultados individuais não fazem parte do pacote.

## Brasil · v1.41.0

Os seis modelos brasileiros estimam **Península Ibérica** e **Insular Ibérico**
separadamente. Os dois modelos do Cone Sul mantêm suas seleções anteriores.
O índice exibe até três nomes por componente. Os códigos originais das
coortes permanecem no catálogo e no JSON para permitir auditoria.

| Componente | Referências no ajuste | Comparação de semelhança |
|---|---|---|
| Península Ibérica | 189 nos modelos amplos e 20 no modelo com imigrantes recentes | 11 regiões, incluindo Galícia, Andaluzia, Aragão e País Basco |
| Insular Ibérico | 9, das mesmas coortes do Cone Sul | Canárias (2), Baleares (4) e Menorca (3) |

As 31 referências das Baleares foram retiradas do conjunto peninsular
amplo. Somente os dois conjuntos baleares usados no Cone Sul entram na
fonte insular, junto das duas referências das Canárias. Não há dupla
contagem. As designações Baleares e Menorca identificam coortes distintas
do painel, embora Menorca pertença ao arquipélago. Açores fica pendente.
A cobertura regional peninsular está limitada às referências disponíveis
na Espanha. Não há base moderna portuguesa compatível neste painel.
Uma nova fonte pode alterar os percentuais e o conjunto de SNPs aproveitado.

### Como o índice indígena escolhe as comparações

A fonte do ajuste brasileiro mantém 20 referências por genótipos e seis
coortes com frequências publicadas de 35 participantes. O índice é calculado
depois do ajuste. Ele usa apenas uma das comparações a seguir em cada análise.

1. Com os seis suplementos padrão, o índice compara as frequências de
   [Ribeiro-dos-Santos et al. (2020)](https://doi.org/10.3389/fgene.2020.548507)
   nos mesmos SNPs medidos nos seis conjuntos e no arquivo analisado. Cada
   grupo recebe a média simples das suas coortes e a mesma suavização
   `(2 × média + 0,5) / 3`. O peso 2 é uma regularização, pois a tabela não
   informa o número de alelos por SNP. Ausências são excluídas da interseção.
2. Sem suporte para essa comparação, ou com outra seleção de suplementos,
   a fonte padrão Suruí/Karitiana usa um índice por genótipos. Ele compara
   Suruí, Karitiana e, se disponíveis para comparação, Piapoco da Colômbia.
   Nenhuma referência colombiana participa do cálculo dos percentuais
   nos modelos brasileiros prontos. A comparação também exclui Piapoco
   se o usuário já tiver selecionado uma das coortes em outra fonte.

| Grupo linguístico no índice amazônico | Coortes | Participantes do estudo |
|---|---|---:|
| Macro-Jê | Kayapó/Xikrin | 8 |
| Tupi-Guarani | Asurini do Koatinemo, Araweté, Wajãpi e Zo’é | 21 |
| Karib | Arara do Iriri | 6 |

Nas duas comparações, o índice exige pelo menos 200 SNPs comuns e massa
efetiva equivalente a 50 SNPs segundo o contexto do HMM. Se faltar suporte,
o relatório indica dados insuficientes. O JSON registra a base utilizada,
o número de SNPs, os identificadores das coortes e as pontuações.
Os nomes linguísticos contextualizam os povos amostrados. Tupi-Guarani
não corresponde a uma amostra específica do povo Guarani. As afinidades
são exploratórias e não determinam pertencimento étnico, língua ou genealogia.

### Reprodução dos dados e migração

O painel AADR v66 HO já contém quatro referências de `Piapoco.HO`.
A extensão agrega duas referências de `Piapoco.DG` com identificadores
individuais distintos. O importador verifica a versão dos arquivos, as
contagens anteriores, os alelos, a origem, o controle de qualidade e a
ausência de duplicatas por `AADR_Individual_ID`. Os dois genótipos estão
disponíveis em 27.357 dos 28.228 SNPs. Apenas contagens agregadas acompanham
a aplicação. Para reconstruir a extensão com os arquivos originais, execute

```bash
python scripts/import_piapoco.py /caminho/ho_merged_plink /caminho/AADR_v66_p1_HO.janno.txt
```

Os modelos prontos das versões 1.39 e 1.40 migram quando correspondem
às receitas arquivadas. Edições manuais dessas versões são preservadas.
O limite passou para 17 fontes para comportar o controle opcional Mende
no modelo de outliers com 16 fontes. As seções de versões anteriores
registram os critérios vigentes à época.

## Haplogrupos na versão 1.40.0

Em **Analisar DNA**, use **Analisar somente haplogrupos** com um RAW ou
VCF de uma pessoa, incluindo VCF.GZ. Selecione GRCh37 ou GRCh38 conforme a
origem do arquivo. A linhagem materna usa coordenadas rCRS. Um VCF contendo
somente as variantes pode ter poucos marcadores informativos. Nenhum alelo
é preenchido por ausência de registro. O limite é de 64 MB descompactados.
O cálculo autossômico continua em GRCh37 e com os mesmos oito modelos.

A cobertura, o suporte das duas árvores do Y e os limites da resolução
ficam disponíveis tanto no modo independente como nos detalhes do resultado.
Em 7.166 indivíduos selecionados do painel AADR, a proporção de grupos
paternos principais comparáveis passou de 45,51% para 54,87%. A concordância
entre as chamadas comparáveis e a anotação permaneceu próxima de 99,7%.
Esse teste interno não mede a precisão de subclados nem a acurácia de um
RAW comercial. Veja [critérios, contagens e reprodução](referencias/haplogrupos/README.md#revisão-1400).

## Interface 2.1 — atualização visual e modo escuro

O aplicativo tem uma navegação reorganizada, identidade violeta, barra lateral em azul noturno e painéis claros. A aba **Analisar DNA** concentra o fluxo de análise; **Modelos** reúne o editor de fontes, a importação/exportação de modelos e os parâmetros avançados. O catálogo e a metodologia permanecem separados. Os detalhes de qualidade, haplogrupos e comparações continuam disponíveis depois do relatório.

O tema pode ser alternado no menu **⋮** (opções Light, Dark ou System). O modo escuro usa superfícies quase pretas, detalhes em violeta e texto claro; o relatório na tela acompanha a escolha. O formato dos downloads HTML e PNG continua claro, sem alteração.

A interface e a paleta estão em `interface.py` e `.streamlit/config.toml`. O relatório HTML e PNG mantém a estrutura simples original, agora com fundo escuro, faixas continentais, pontos coloridos, percentuais à direita e os haplogrupos abaixo do nome. Os downloads continuam sem as linhas de referências. A paleta assegura contraste mínimo de 4,5:1 nas faixas com texto branco.

A interface 2.1 mantém o tema escuro e o formato dos downloads. A revisão 1.32.0 acrescenta frequências amazônicas complementares ao modelo indígena brasileiro dos seis presets; a matriz de contagens original, cobertura obrigatória, HMM e limiares de Traço permanecem preservados.

## Publicar no Streamlit Community Cloud

Abra [Streamlit Community Cloud](https://share.streamlit.io/), crie um aplicativo e use:

| Campo | Valor |
|---|---|
| Repository | `projects-yuri/AutossomalRAWDATA` |
| Branch | `main` |
| Main file path | `app.py` |
| Python (Advanced settings) | `3.12` |

As dependências estão em `requirements.txt`, o tema em `.streamlit/config.toml` e as referências em `referencias/`. Não é necessário Colab, chave de API ou upload manual do painel. O primeiro cálculo pode levar mais tempo para compilar o HMM com Numba; GPU não é necessária.

## Usar

1. Envie seu RAW na barra lateral ou clique em **Carregar demonstração**.
2. Confirme **GRCh37 / build 37** e escreva o nome do relatório.
3. Escolha um modelo pronto; a seleção é aplicada imediatamente. **Carregar modelo** restaura o padrão selecionado. Na aba **Modelos**, expanda as fontes para editar suas populações.
4. Opcionalmente, na aba **Modelos → Configuração avançada**, use **Escolher uma população conhecida** para substituir uma fonte ou adicionar outra.
5. Clique em **Analisar DNA**. Baixe a imagem PNG, o relatório HTML ou o ZIP completo.

O modelo pode ser exportado/importado em JSON, incluindo as fontes e os parâmetros. Uma mesma população não pode ser usada em duas fontes. Adicionar/substituir uma população conhecida transfere essa referência entre as fontes, sem fixar percentuais. Fontes removidas redistribuem seus pesos entre as que permanecerem.

## Painel de referência

- **282 entradas de catálogo**, incluindo coortes de origem e seus recortes alternativos, compiladas a partir do subconjunto HO fornecido e das extensões públicas descritas abaixo.
- **28.228 marcadores autossômicos antes dos filtros**. O total aproveitado depende do RAW e das fontes escolhidas. Não é o AADR completo.
- Contagens alélicas e quantidades de genótipos presentes por população, sem IDs amostrais. Os grupos pequenos mantêm seus tamanhos reais. A soma de perfis no catálogo não representa uma deduplicação entre coortes externas.
- O aplicativo reúne o catálogo inicial de `referencias/populacoes.csv` e as extensões em `referencias/`.

### Composições históricas anteriores à separação peninsular e insular

| Modelo pronto | Península Ibérica | Fontes francesas, italianas, alemãs/centro-europeias e eslavas/polonesas |
|---|---|---|
| Brasil - Sem Amostras de Imigrantes Recentes | Península Ibérica: 220 referências em uma fonte única | Excluídas |
| Brasil - Amostra com Imigrantes Recentes | 20 referências: Galícia, Andaluzia e Extremadura | Alemanha/Central 32, Itália 7, Eslavos/Polacos 26; sem França |
| Brasil - Imigrantes Controlados | As mesmas 220 referências do modelo sem imigrantes | Alemanha/Central 14, Itália 7, Eslavos/Polacos 4; sem França |
| Amostras imigrantes controladas (Outlier Brasileiros) | As mesmas 220 referências do modelo 3 | Modelo 3 + França 9 (Bretanha francesa) |
| Brasil - Imigrantes Supercontrolados (experimental) | As mesmas 220 referências do modelo 3 | Alemanha 4, Itália 4, Eslavos/Polacos 1; Ashkenazi 1; sem França |
| Brasil - Sem Imigrantes & Indigena/Judeu Controlado | As mesmas 220 referências do modelo 1 | Excluídas; Suruí/Karitiana 20, sefardita Turquia 8 e Ashkenazi 1 |
| Cone Sul — Modelo Colonial Padrão | Espanha 18, Ibérico Insular 9 | Excluídas; indígenas pré-coloniais 11, sefardita 4; fontes africanas reduzidas |
| Cone Sul — Modelo Moderno (Imigrantes Controlados) | Espanha 18, Ibérico Insular 9 | Itália 6, Alemanha/Central 6, Eslavos/Polacos 4, França 6, Ashkenazi 4 |

São oito opções prontas: as seis brasileiras e os modelos colonial e moderno do Cone Sul. As fontes africanas, indígenas, Ashkenazi, Norte da África e o grupo sefardita combinado permanecem nos seis modelos brasileiros. Os nomes
indicam a seleção de fontes e não provam a data de chegada de ancestrais.

**Judeu Sefardita — MENA & Europa:** o modelo 1 sem imigrantes usa um grupo
intermediário de **20 indivíduos**, Turquia (8), Bulgária (6) e comunidades
judaicas marroquinas (6). Os modelos com imigrantes e controlado mantêm
**14**, Turquia (8) e Bulgária (6). Bulgária complementa SNPs suficientemente
medidos, sem imputação. Os grupos de 14, 20 e 36 permanecem comparáveis no
diagnóstico do modelo sem imigrantes. Ashkenazi continua separado (8).
As escolhas trocam sensibilidade e atribuição cruzada, sem teto de percentual.

**Druze:** removido dos três modelos prontos e de todos os cenários interativos. A população permanece no catálogo e nas receitas históricas offline para reprodutibilidade, sem entrar automaticamente nos ajustes atuais.

**Histórico das referências e lacunas do Brasil antes da incorporação de Portugal**

| Fonte | Referências efetivamente usadas | Ausências |
|---|---|---|
| Península Ibérica | Sem imigrantes e controlados: **n=220** (189 continentais + 31 baleares); com imigrantes recentes: **n=20** (Galícia, Andaluzia e Extremadura) | Uma fonte por modelo; identidades originais preservadas no catálogo e relatório |
| Ibéricos Atlânticos — Açores & Madeira | Nome reservado, sem fonte ativa nos modelos prontos | Canários não são reclassificados como açorianos/madeirenses; não recebe percentual |
| Alemanha & Europa Central | German (GSE73996; **n=22**) e Czech.HO (**n=10**); total **n=32** | Ingleses removidos do padrão; uma população alemã e uma centro-europeia (tcheca), com contagens reais de genótipos |
| França | Bretanha francesa (`French_Brittany.HO`); **n=9**, somente no modelo Outlier Brasileiros | Referência regional, não representante de toda a França; o modelo não detecta outliers automaticamente |
| Península Itálica & Mediterrâneo | Lombardia (3) e Campânia (4); **n=7**, nos modelos 2 e 3 | Conjunto restrito; as alternativas ampliadas ficam nos diagnósticos, sem teto percentual |
| Judeu Ashkenazi | `Jew_Ashkenazi.HO`; **n=8**, separado em Europeu | Não é uma estimativa de religião pessoal |
| Golfo da Guiné | Yoruba, Esan, Igbo e Mende; **n=34** | Ghana, Togo e Benim ainda ausentes |
| Bantos Ocidentais | `Kongo.DG` n=1 + Umbundu n=20 + Nyaneka n=13 + Ganguela n=6 (Semo 2019), **n=40** | Kongo ainda tem somente um indivíduo; coorte Kongo maior exige autorização |
| Bantos Orientais | Somente BantuKenya, LWK e Luhya, **n=14** | Moçambique fora do modelo padrão desde a versão 1.5.3 |
| Caçadores-coletores da África Central | Mbuti (10 indivíduos) | Uma população |
| Caçadores-coletores da África Austral | Ju_hoan_North (5 indivíduos) | Uma população |
| Indígenas Americanos | Somente Brasil: Suruí (8) + Karitiana (12), **20 indivíduos**, mais seis coortes amazônicas complementares com frequências publicadas (35 participantes) | Sem atribuição tribal individual |
| Senegâmbia & Mandingas | Mandenka_Controlled8.HO: **8** | Subamostra fixa de Mandenka.HO, sem Fulani ou teto de percentual; nunca combinar com a coorte original |
| Norte da África | Somente Moroccan (10), nos três modelos | Mozabite permanece no catálogo e nas auditorias históricas |
| Judeu Sefardita — MENA & Europa | Sem imigrantes: **n=20**; demais modelos: **n=14** | Aproximação heterogênea; não mede especificamente sefarditas ibéricos nem possui teto de percentual |
| Povos Eslavos & Polacos | Um polonês, 15 ucranianos, dez bielorrussos; **n=26** | Suporte polonês pequeno; não é uma medida especificamente polonesa |

Entre as versões 1.9.0 e 1.11.0, Península Itálica & Mediterrâneo usou Toscani in Italia (TSI); na 1.12.0 usou norte da Itália (21 indivíduos); na 1.13.0 usa norte (20) e Campânia (4); Alemanha & Europa Central usa referências alemãs e tchecas; Golfo da Guiné usa Yoruba/Esan e exclui Igbo; o grupo Sefardita/Mizharim foi separado de Ashkenazi. Na versão 1.8.0, Druze foi transferido para uma comparação levantina; na 1.9.0, foi removido dos modelos prontos e dos cenários interativos, preservando as contagens originais no catálogo. Os bantos ocidentais permanecem com 40 referências. Nenhum percentual é fixado, transferido ou calibrado para uma pessoa. Os modelos antigos são atualizados automaticamente quando reconhecidos como padrões; configurações personalizadas são preservadas, e o botão “Carregar modelo” aplica o padrão atual.

Componentes **estritamente abaixo de 0,01% não aparecem listados** no HTML, PNG, tabela da interface ou `percentuais.csv`. Grupos sem componentes visíveis também são ocultados. Os grupos são ordenados pelo total, e os componentes dentro deles também aparecem do maior para o menor, com desempate estável. Os cabeçalhos mantêm os totais originais, incluindo os pequenos valores ocultos. Nada é zerado ou redistribuído. `resultado.json` e `cromossomos.csv` preservam todos os valores numéricos integrais para auditoria; por isso, a soma das linhas visíveis pode diferir ligeiramente dos totais originais.

Historicamente, na v1.4, o rótulo “Ibérico” reuniu 172 continentais e apenas duas referências canárias HO, sem subdivisão atlântica. Nas versões 1.15–1.17, os 416 canários de 2018 participaram do modelo sem imigrantes e não são combinados com as duas HO por possível sobreposição entre coortes. `scripts/extend_european_references.py` reproduz a ampliação continental da versão 1.4.2; `scripts/extend_english_references.py` reproduz a extensão inglesa da versão 1.5.0. Ambos verificam hash do BED, todos os marcadores/alelos e IDs normalizados para deduplicação. A pequena referência canária não valida ascendência atlântica pessoal.

As fontes modernas irlandesas e alemãs não constam do subconjunto autorizado do projeto. O [Irish DNA Atlas](https://www.nature.com/articles/s41598-017-17124-4) requer contato com o autor para acesso; exemplos de coortes europeias modernas em [Gretzinger et al. 2024](https://www.nature.com/articles/s41562-024-01888-7) são disponibilizados mediante acesso via EGA. Nenhum pedido foi enviado em seu nome. Essa busca não demonstra que todo conjunto possível seja fechado. O aplicativo informa a ausência e continua com as referências realmente disponíveis.

O painel original foi preservado e ampliado com genótipos reais de fontes científicas públicas. Todos os novos registros passam por correspondência exata de rsID/cromossomo/posição e harmonização dos alelos. Loci não tipados permanecem com contagem de chamadas igual a zero, sem imputação. Os filtros de cobertura são aplicados depois, a cada análise. `scripts/import_plink_reference.py` implementa a importação; testes cobrem troca de alelos, complementação de fita, genótipos ausentes e preservação das contagens existentes.

### Fontes públicas adicionadas na versão 1.4

- **Canárias modernas:** Guillen-Guio et al. (2018), DOI [10.1093/molbev/msy190](https://doi.org/10.1093/molbev/msy190). 416 pessoas de sete ilhas; 4.291 SNPs compatíveis. [PLINK público dos autores](https://www.iter.es/wp-content/uploads/2018/09/AffyCEU1_data_from_Canary_Islanders_MBE-Guillen-Guio-et-al.2018.zip).
- **Angola e Moçambique:** Semo et al. (publicação online 2019; volume 2020), DOI [10.1093/molbev/msz224](https://doi.org/10.1093/molbev/msz224), [E-MTAB-8450](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8450). O arquivo público contém 200 indivíduos e 2.612.357 marcadores antes dos filtros deste app; 18.229 marcadores coincidem com o painel-base. Os 200 indivíduos são divididos em 15 grupos; 20 Umbundu entram no grupo ocidental. Os 161 moçambicanos, usados no grupo oriental até a versão 1.5.2, permanecem no catálogo para seleção manual e diagnóstico opcional. Nyaneka (13) e Ganguela (6) passam a integrar o padrão ocidental na versão 1.5.0. [PLINK processado público](https://www.ebi.ac.uk/biostudies/files/E-MTAB-8450/plinkformat.gzip). O estudo disponibiliza os dados para pesquisa acadêmica; preservar os termos originais, inclusive para qualquer uso comercial.

Os hashes dos arquivos, a orientação dos alelos e as contagens adicionadas estão em `referencias/manifesto.json`. O repositório inclui apenas contagens agregadas, não os arquivos com genótipos individuais.

**Pendências verificadas:** não foi localizado um painel aberto de Açores com SNPs suficientes; os estudos encontrados de HLA, STRs e 19 SNPs de doenças não servem para este HMM. Ghana tem conjuntos relevantes sob acesso controlado. Uma coorte maior de Kongo (238 no artigo) está no EGA `EGAD00001011992`, com autorização institucional e acordo de acesso. Esses dados não foram obtidos e não estão representados como importados. Veja `referencias/pesquisa_fontes.json` para fontes e status. Nenhum pedido de acesso foi enviado em nome do usuário.

## Idiomas / Languages / Idiomas

Selecione **Português**, **English** ou **Español** no topo. A interface, as categorias, os nomes dos modelos, os avisos e os relatórios HTML/PNG acompanham a seleção. Mudar o idioma preserva as fontes e os percentuais: apenas as apresentações e os arquivos de relatório são regenerados. O JSON de auditoria mantém rótulos canônicos e registra `report_language`; nomes escritos pelo usuário são preservados. Os IDs de referência e as chaves do JSON permanecem estáveis para importação entre idiomas.

## Formatos aceitos

- Ancestry: `rsid chromosome position allele1 allele2`.
- 23andMe: `rsid chromosome position genotype`.
- MyHeritage: `RSID,CHROMOSOME,POSITION,RESULT`.
- RAW unificado com dois pares de alelos por linha; discordâncias são excluídas.
- TXT, CSV ou TSV, com opção de GZ/ZIP. O ZIP deve conter exatamente um RAW textual.

Limite de 64 MB tanto para o arquivo enviado quanto para o RAW descompactado. Apenas autossomos 1–22, rsIDs e posições compatíveis e alelos A/C/G/T. O cálculo autossômico não aceita G25, K36, VCF ou relatórios de percentuais. VCF de uma pessoa está disponível na análise independente de haplogrupos. O painel usa build 37 conforme os metadados herdados; a implementação não faz liftover nem auditoria independente do build. Um RAW que declare build 38 é rejeitado.

## Cálculo e limites

O núcleo Python soma as contagens ponderadas de A1 das populações de cada fonte e estima frequências com meia contagem adicional por alelo. Harmoniza por rsID, cromossomo, posição e fita; descarta chamadas conflitantes e SNPs A/T ou C/G ambíguos. Só as chamadas presentes no painel são retidas em memória durante a harmonização.

Por padrão, exige 80% de cobertura nas referências obrigatórias de cada fonte e espaçamento mínimo de 0,005 cM. Referências explicitamente suplementares entram apenas nos loci em que atingem a mesma cobertura; sua ausência não descarta loci medidos pelo núcleo obrigatório. Os grupos obrigatórios e suplementares de cada modelo estão identificados no JSON. Um HMM diploide não faseado ajusta as fontes por máxima verossimilhança, com reinício por cromossomo e retenção `exp(-8 × distância_em_Morgans)`. Dois pontos iniciais são testados; nenhuma proporção pessoal é fixada. O limite inferior numérico dos pesos é `1e-8`. A transição não data a mistura.

Os posteriores são integrados pela extensão física coberta com regra trapezoidal, sem extrapolar extremidades e excluindo lacunas de 2 Mb ou mais. Os parâmetros de mistura e o percentual por extensão são registrados separadamente. Falha de convergência é mostrada explicitamente. O JSON inclui filtros, fontes, tamanhos, SNPs, cobertura e diagnósticos.

**Protótipo exploratório independente**, sem validação externa de acurácia ou intervalos de confiança. Não é uma reprodução da 23andMe, qpAdm ou Global25. Resultados dependem das fontes e parâmetros. A demonstração simula genótipos sob as hipóteses do próprio modelo; não é evidência de acurácia para pessoas reais.

## Dados da sessão

O RAW é processado no servidor Streamlit durante a sessão, em memória. O código não o adiciona ao repositório, não o escreve em disco e não o envia a serviços de ancestralidade. Não há cache compartilhado de RAW ou resultados. Apenas o painel público de referência é compartilhado entre sessões, com arrays protegidos contra escrita.

A exportação usa uma pasta temporária isolada por requisição, contendo apenas os resultados, e a remove ao terminar. Os bytes para download ficam no estado da sessão. O ZIP exportado contém:

- `ancestralidade.png` e `relatorio.html`;
- `percentuais.csv` e `cromossomos.csv`;
- `resultado.json` e `modelo.json`.

Esses arquivos não contêm o RAW, mas revelam resultados de ancestralidade e o hash do arquivo. **Limpar esta análise** remove as referências ao upload e aos resultados do estado ativo da sessão; não é uma garantia de apagamento forense da infraestrutura de hospedagem.

## Executar localmente

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

Recomendado Python 3.12. Também existe uma interface por linha de comando:

```bash
python executar.py meu_raw.txt --nome "Minha análise" --modelo "América Latina"
python executar.py meu_raw.txt --modelo-json meu_modelo.json --saida resultados/personalizado
```

## Testes

```bash
python -m unittest discover -s tests -v
```

Incluem comparação do HMM com transições densas, reinício cromossômico, formatos/compressão do RAW, complementação de fita, conflitos e filtros; fluxo sintético completo; testes do Streamlit com upload, demonstração, importação/edição de modelos, exportação e isolamento entre sessões.

## Origem dos dados e licença

O código mantém a licença Apache 2.0 do repositório. Os dados de referência são um componente de terceiros e continuam sujeitos aos termos e atribuições de suas fontes; a licença do código não os relicencia.

Painel de origem fornecido para o projeto: `MADAI4342_ho_v66_HO_plink.zip`, atribuído ao AADR v66. SHA256 do BED original: `210c9141318fa90e75ef7680ed4c1564158dfbd3860b36a39d63c59ad6650fdf`. Os metadados de versão, build e mapa foram herdados da análise anterior, sem auditoria independente nesta implementação.

- [AADR / Harvard Dataverse](https://doi.org/10.7910/DVN/FFIDCW)
- [Artigo do AADR](https://doi.org/10.1038/s41597-024-03031-7)
- [Instruções oficiais de publicação do Streamlit](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy)


## Revisão bantu e apresentação — versão 1.5.2

Os grupos aparecem do maior para o menor total: Subsaariano fica acima de Europeu quando seu total é maior. O rodapé textual foi removido das exportações HTML/PNG. A metodologia, as limitações e os diagnósticos permanecem no aplicativo e no JSON de auditoria.

A composição geográfica da versão 1.5.2 foi conferida no catálogo e nas fontes originais: o grupo oriental incluía 14 referências quenianas e 161 moçambicanas; o ocidental tem Kongo (1), Umbundu (20), Nyaneka (13) e Ganguela (6). Nenhum dos três grupos angolanos está no oriental. Moçambique representava **92% dos indivíduos do pool oriental** dessa versão, que somava as chamadas por indivíduo. Essa concentração pode influenciar a afinidade do pool; o tamanho da referência não é diretamente um percentual de ancestralidade.

O script `scripts/audit_bantu_references.py` retira uma população por vez e compara dois agrupamentos: o pool histórico da versão 1.5.2 e uma média regional Quênia/Moçambique. O diagnóstico usa verossimilhança de alelos independentes sobre contagens reais, **não valida o HMM nem a ancestralidade de uma pessoa**. Na auditoria por população, a média do peso associado ao grupo geográfico esperado foi 27,78% para os ocidentais e 76,07% para os orientais com o pool histórico; a média regional mudou esses valores para 35,01% e 50,05%. Esses valores são pesos condicionais do teste, não acurácia de classificação nem percentuais ancestrais desses povos. Equilibrar regiões melhorou um lado e piorou o outro; não houve fundamento para substituir o padrão por essa alternativa ou transferir amostras moçambicanas ao grupo ocidental. Resultados completos em `referencias/auditoria_bantu.json`. Também foram reconstruídas diretamente do PLINK original as 15 colunas de contagens de Angola/Moçambique: todas coincidiram com o painel, inclusive chamadas zero fora dos 18.229 SNPs compartilhados. Os 200 IDs desse estudo são distintos; as 14 referências quenianas também têm IDs distintos no arquivo original.

Após uma análise, abra **Comparar referências bantu** e execute o diagnóstico do próprio RAW. São feitos três ajustes: Quênia + Moçambique, Quênia sem Moçambique e Moçambique sem Quênia. Todos usam a interseção de SNPs compatíveis, com as mesmas posições finais, espaçamento, parâmetros e demais fontes. O hash dos loci utilizados é conferido entre as três análises. A tabela exibe Ocidentais, Orientais, total bantu e total subsaariano; o JSON registra as configurações, resultados e hashes. A comparação não altera o relatório principal e pode usar menos SNPs que ele. É um teste de sensibilidade, sem metas baseadas em outro serviço ou proporções pessoais esperadas.

As imagens comparativas não disponibilizam o RAW ou o modelo proprietário do outro serviço; os percentuais de José Pedro não foram recalculados durante esta revisão. O outro relatório não é usado como alvo de calibração.


## Padrão oriental — versão 1.5.3

“Bantos Orientais” agora usa somente `BantuKenya.HO`, `LWK.HO` e `Luhya.HO`, somando **14 referências quenianas**. As doze populações moçambicanas não participam da análise padrão. Os bantos ocidentais e as demais fontes mantêm suas referências. Sessões antigas com o pool oriental completo de 175 pessoas são atualizadas para Quênia; resultados antigos são invalidados para exigir novo cálculo. Modelos importados explicitamente continuam usando as populações que o usuário selecionou.

As amostras de Moçambique são preservadas no catálogo e nos cenários opcionais de sensibilidade, acionados separadamente; esses cenários não substituem o relatório principal. O script de auditoria reproduz explicitamente o painel histórico Quênia + Moçambique, independente da mudança no padrão. Nenhuma proporção pessoal foi fixada ou transferida; alterar as referências exige recalcular o RAW.

### Referência alemã moderna (v1.7.0)

O grupo Alemanha & Europa Central usa exclusivamente `German_GSE73996` e `Czech.HO`. A referência alemã contém os 22 alemães modernos identificados na série [GSE73996](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73996), disponibilizada pelo grupo de Michael Hammer/Universidade do Arizona. Os arquivos públicos originais estão no [repositório FTP do GEO](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE73nnn/GSE73996/suppl/). Não são britânicos, CEU ou indivíduos antigos reclassificados.

A importação converteu coordenadas hg18 para GRCh37 com a cadeia pública UCSC e exigiu correspondência exata de rsID, cromossomo, posição e alelos: **8.497 SNPs compatíveis**, dos quais 484 precisaram trocar A1/A2. Posições sem medição permanecem ausentes, sem imputação. O manifesto registra checksums da fonte, conversão e cobertura. Para reproduzir, instale `pyliftover==0.4.1` e execute `python scripts/extend_german_references.py /caminho/SIBERIA /caminho/hg18ToHg19.over.chain.gz`. Apenas contagens agregadas são incluídas no aplicativo. O painel tcheco possui dez indivíduos; não há garantia de que essas duas populações representem toda a diversidade centro-europeia.

### Correção da cobertura de painéis parciais (v1.7.1)

O chip alemão mede 8.497 dos 28.228 SNPs do painel. Exigir 80% de indivíduos no pool alemão/tcheco em todos os loci eliminava também marcadores válidos das demais fontes. Agora `optional_populations` declara os alemães como suplemento; os dez tchecos são a base de cobertura desse grupo. Ambos entram na média de contagens onde há medição suficiente; loci sem leitura alemã usam apenas os indivíduos tchecos medidos. Não há imputação, preenchimento como alelo de referência ou alteração das contagens originais. Grupos sem suplemento, inclusive os bantos, mantêm a regra anterior.

A média continua ponderada pelos indivíduos efetivamente medidos, com `(A1 + 0.5) / (2 * called + 1)`. Médias iguais por população foram examinadas como sensibilidade, sem fundamento para substituir todas as médias do painel. Não foram alteradas as populações indígenas ou judaicas para atingir resultados pessoais. O componente Sefardita/Mizharim permanece um proxy heterogêneo sensível ao painel; convergência numérica não valida essa atribuição genealógica.

O JSON inclui o número de loci que passariam pelo filtro conjunto antigo e a cobertura observada de cada população nos SNPs finais, com mínimo, mediana e máximo de indivíduos medidos por fonte. A seção de qualidade apresenta esses tamanhos efetivos. Exportação e importação de modelos preservam a política; editar as populações de uma fonte remove a política suplementar anterior, e padrões conhecidos antigos são migrados automaticamente. Nenhum RAW ou resultado individual é incluído no repositório.

### Revisão judaica (v1.8.0)

O pool histórico tinha 39 drusos entre 79 pessoas: 49,4% da referência rotulada como Sefardita/Mizharim não era judaica. A revisão separa identidade de referência e afinidade levantina compartilhada, sem modificar os oito indivíduos Ashkenazi nem calibrar percentuais pessoais. Não há novos genótipos ou alteração nas contagens do painel.

Na versão 1.8.0, a interface oferecia uma comparação histórica que incluía Druze. Esse cenário foi removido da interface na versão 1.9.0. O JSON guarda configurações, verossimilhanças, suporte, hashes dos loci e a amplitude dos coeficientes. Essa amplitude é sensibilidade ao modelo, não intervalo de confiança, evidência de segmentos IBD ou probabilidade de genealogia judaica. Executar a comparação não modifica o relatório principal.

`python scripts/audit_jewish_references.py > referencias/auditoria_judaica.json` reproduz a retirada de uma população inteira antes do ajuste por verossimilhança de alelos independentes. Na comparação de nove populações ibéricas/europeias/mediterrâneas, a média do peso Ashkenazi passou de 1,82% no pool histórico para 1,69% no cenário separado; o peso Sefardita/Mizharim passou de 18,44% para 11,61%. Esses números descrevem coeficientes em referências de comparação; **não são taxas de falso positivo, porcentagens ancestrais reais ou validação do HMM**. A atribuição continua ambígua, e a revisão não garante que todo coeficiente judaico individual diminua.

Também foram examinados perfis individuais públicos após retirar suas próprias chamadas das contagens de treinamento, refazendo o HMM sobre loci idênticos. Alguns pesos judaicos diminuíram e outros aumentaram; perfis de referência Ashkenazi também se dividiram entre fontes. Isso reforça a limitação de interpretar os coeficientes atuais como percentuais genealógicos precisos. Esses controles não são uma amostra populacional representativa nem calibração externa.

Referência científica de contexto: [Kopelman et al. (2020), High-resolution inference of genetic relationships among Jewish populations](https://doi.org/10.1038/s41431-019-0542-y). O estudo distingue grupos Ashkenazi, sefarditas, norte-africanos e mizrahi e compara vizinhos não judaicos. A composição do aplicativo continua pequena e não reproduz a análise de alta densidade desse estudo.

### Histórico: Itália central e remoção de Druze (v1.9.0)

Na versão 1.9.0, o padrão italiano passou a usar a coorte inteira **Toscani in Italia (TSI), n=107**, identificada como `Tuscany.DG` no PLINK original. Substitui Calábria/Sicília nos três modelos, mantendo o nome Península Itálica & Mediterrâneo. `python scripts/extend_tuscan_references.py /caminho/ho_merged_plink` reproduz a importação, verificando SHA-256 do BED, marcadores, alelos e duplicatas HO/DG. Nenhum indivíduo foi selecionado ou excluído por porcentagens judaicas/MENA ou por resultados de uma pessoa. As contagens anteriores foram preservadas.

A [descrição oficial Toscani in Italia do Coriell](https://www.coriell.org/1/NHGRI/Collections/1000-Genomes-Project-Collection/Toscani-in-Italia-TSI) situa a coleta na Toscana, perto de Florença, e orienta que a coorte não seja tratada como representante de todos os italianos. Os 107 indivíduos são o subconjunto disponível no arquivo do projeto; não correspondem necessariamente a todo o catálogo atual do Coriell.

A comparação de frequências públicas em `referencias/auditoria_italiana.json`, reproduzida por `scripts/audit_italian_references.py`, usa os mesmos loci e uma distância FST com correção para tamanho amostral. O painel toscano mostrou menor proximidade com as referências Ashkenazi, judaica da Turquia e marroquina do que o pool Calábria/Sicília nessa métrica. Isso **não garante coeficientes judaicos/MENA menores**, nem prova ausência de ancestralidade compartilhada. Trocar referências próximas pode aumentar o peso associado à Itália e reduzir Ibérico; o relatório identifica explicitamente a faixa como afinidade regional, sem comprovar origem italiana recente. Nenhum coeficiente é fixado, zerado ou redistribuído por regra.

Druze não participa dos padrões ou dos três cenários interativos atuais: padrão sem Druze, referência judaica mediterrânea, e controle sem Ashkenazi. O controle sem Ashkenazi exibe ausência de referência como traço, não como estimativa zero; não entra na faixa de sensibilidade dos cenários que contêm as duas referências. O ganho de verossimilhança ao incluir Ashkenazi é um controle de ajuste e não confirmação genealógica. Receitas históricas offline que usam Druze estão explicitamente isoladas da comparação atual.

Configurações antigas e modelos importados removem Druze, inclusive do antigo grupo levantino separado. Na versão 1.9.0, os pools italianos padrão conhecidos migravam para TSI; na 1.12.0, migram para o norte italiano; as demais seleções personalizadas são preservadas.


### Histórico: ampliação ibérica e judaica (v1.10.0)

Inclui os 17 indivíduos continentais ainda não representados nas famílias modernas
Castilla-La Mancha, Catalonia, Murcia e Valencia, e oito indivíduos adicionais nas
famílias judaicas da Líbia, Marrocos e Iraque. As seis referências iraquianas já
presentes no catálogo também entram no grupo Sefardita/Mizharim. O grupo passa a
54 indivíduos; o Ibérico passa a 191. Os números contam indivíduos, não fornecem
peso prévio ao coeficiente. Não há meta, piso ou teto de ancestralidade.

O importador verifica BED, marcadores e alelos e deduplica identidades HO/DG,
incluindo famílias anteriormente importadas sob outros IDs. Famílias modernas
completas elegíveis são utilizadas; indivíduos não são selecionados por afinidade.
Não foram encontrados portugueses modernos adicionais no subconjunto disponível.
Referências antigas portuguesas não substituem uma coorte portuguesa moderna.

O modelo adicional **América Latina — sem fonte italiana** explicita a hipótese
de excluir essa fonte da comparação. A exclusão é preservada ao atualizar,
exportar e importar a configuração. Os relatórios registram que essa escolha
não estima 0% italiano. O modelo geral com TSI continua disponível para comparação;
nenhuma configuração é escolhida pelo percentual que produz em uma pessoa.

Judeus sefarditas, norte-africanos e mizrahim apresentam estrutura interna;
aumentar a coorte não transforma esse agrupamento em um teste genealógico
sefardita específico. Consulte [Kopelman et al. (2020)](https://doi.org/10.1038/s41431-019-0542-y).
Druze permanece excluído. Receita: `python scripts/extend_iberian_jewish_references.py /path/to/ho_merged_plink`.


### Histórico: revisão conjunta (v1.11.0; retirada da interface na v1.12.0)

Selecionar um modelo aplica as fontes imediatamente e limpa o relatório anterior;
o botão Carregar modelo permanece para restaurar o padrão selecionado. O resultado
mostra explicitamente se suas fontes incluem a referência italiana.

A revisão conjunta avalia um desenho fatorial de oito cenários, cruzando:

- Ibérico completo (191 indivíduos) ou exclusão geográfica de bascos/canários (180).
- Inclusão ou omissão explícita de Toscani in Italia (107).
- Grupo judaico amplo (54) ou mediterrâneo (30), mantendo Ashkenazi separado.

Cada fonte agrupa contagens alélicas dos indivíduos observados. É uma frequência
média por SNP, não um modelo de haplótipos de cada população interna. A revisão
testa a sensibilidade à composição dessas médias, sem declarar uma referência
superior ou escolher percentuais desejados. Basco e canário não são rotulados como
referências inválidas: sua omissão é um controle geográfico da média ibérica.
O grupo mediterrâneo judaico também não equivale a sefarditas ibéricos específicos.

Todos os cenários usam a interseção de cobertura e o mesmo espaçamento e hash de
SNPs. Referência italiana omitida é nula no JSON e um traço na tabela, não 0%.
O relatório principal não muda; o JSON da revisão guarda configurações e
métricas para reproduzir cada cenário. Isso é sensibilidade de modelo, não
validação genealógica ou intervalo de confiança. Configurações personalizadas
incompatíveis desabilitam o diagnóstico, sem alterar suas referências.


### Histórico: modelo único América Latina com Itália mantida (v1.12.0)

Há um único preset América Latina. A alternativa sem fonte italiana e a revisão
fatorial que oferecia sua omissão foram retiradas da interface. Configurações
antigas reconhecidas, inclusive o preset sem Itália, migram para o preset atual;
seleções personalizadas continuam editáveis. A aplicação imediata do seletor e a
limpeza de resultados anteriores permanecem.

O grupo italiano mantém o rótulo Península Itálica & Mediterrâneo e passa a usar
**norte da Itália (21 indivíduos: 20 HO e 1 DG adicional deduplicado)**, em lugar
de TSI. O perfil é geograficamente mais restrito: não representa toda a Itália.
Emília, Lombardia, Piemonte, Vêneto e Trentino também foram importados como
coortes inteiras para o catálogo e para controles independentes por região.
Não foram selecionados indivíduos por baixo componente judaico ou MENA.

O grupo ibérico passa de 191 para **222 indivíduos**, acrescentando 31 baleares
únicos (Baleares, Eivissa, Mallorca e Menorca) sem aumentar o peso dos mesmos
indivíduos por aliases HO/DG. Isso amplia a cobertura insular espanhola;
não acrescenta portugueses continentais. O subconjunto local não os contém e os
estudos portugueses identificados exigem contato com os pesquisadores ([Pimenta et al., 2019](https://doi.org/10.1038/s41598-019-44121-6)). Não usamos
portugueses antigos nem genótipos simulados como substitutos modernos.

A auditoria pública `referencias/auditoria_especificidade_italiana.json` compara
Toscana, Norte e Norte regional em 17 grupos de referência retirados do treino,
com remoção de aliases regionais e os mesmos SNPs entre candidatos por grupo.
A restrição ao Norte reduz os pesos italianos atribuídos aos controles ibéricos
e judaicos, mas também reduz o peso italiano retido nos controles italianos.
Portanto, ela **não demonstra maior acurácia genealógica**; documenta um compromisso
entre menor absorção e menor sensibilidade. Os pesos são de máxima verossimilhança
sobre médias populacionais, não taxas de falso positivo individuais de HMM.
Não há garantia de zero sobreposição nem teto ou piso de ancestralidade.
Receita: `python scripts/audit_italian_specificity.py`.

Os arquivos anteriores descrevem versões históricas; a configuração atual é a
v1.12.0 descrita nesta seção. Sefardita/Mizharim permanece com 54 referências
judaicas, sem Druze. Nenhum percentual de uma pessoa orienta a importação ou é
incluído no repositório.


### Histórico: Trace e referências regionais (v1.13.0)

O modelo América Latina permanece único, com a fonte italiana mantida.
Península Ibérica substitui o nome Ibérico e utiliza **220 indivíduos modernos**
espanhóis continentais e baleares, sem Canárias ou Açores. Preservamos coortes
geográficas completas, sem selecionar indivíduos por suposta pureza genética.
Os ibéricos modernos refletem a história regional; não misturamos artificialmente
genomas romanos ou germânicos antigos para fabricar um perfil ou um resultado.
Portugueses modernos ainda não estão disponíveis no subconjunto.

Península Itálica & Mediterrâneo passa a usar exatamente duas populações:
`Italian_North.HO` (20 indivíduos) e `Italian_Campania.HO` (4). Uma população não
significa um indivíduo. A Campânia oferece uma referência meridional geográfica,
não uma garantia de ausência de afinidade MENA ou judaica. Sua amostra pequena
limita a resolução. Povos Eslavos & Polacos usa um polonês, 15 ucranianos e dez
bielorrussos (26 indivíduos); não é uma referência polonesa grande ou uma medida
específica de ascendência polonesa.

No América Latina, o antigo pool Sefardita/Mizharim é substituído por **Judeu
Sefardita — Balcãs**, com os seis sefarditas búlgaros de
[Behar et al. (2010), GSE21478](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21478).
**Judeu Sefardita — Ibéria fica explicitamente não estimado**, sem percentual,
porque não foi incorporada uma coorte autossômica ibérica adequada. Não usamos
judeus turcos, mizrahim, norte-africanos, haplogrupos ou genótipos sintéticos para
inventar essa distinção. O catálogo conserva as referências anteriores para
configurações personalizadas; os outros presets preservam seus pools amplos.

A importação búlgara usa as seis amostras inteiras GSM536658–GSM536663, GPL8887 e
conversão única hg18→hg19 com confirmação exata de rsID/cromossomo/posição.
Hashes dos arquivos e da cadeia ficam no manifesto. Para os SNPs não palindrômicos,
a [regra oficial Illumina A/B](https://knowledge.illumina.com/microarray/general/microarray-general-reference_material-list/000001521)
identifica A como A/T e B como C/G, invariantes sob complementação. SNPs
palindrômicos, locais incompatíveis e chamadas desconhecidas ficam ausentes,
sem imputação. Há 14.367 loci elegíveis no painel. Duplicatas são verificadas
contra o PLINK original em 1.000 loci determinísticos e dentro da coorte.
Somente contagens agregadas entram no app. A interseção de SNPs pode diminuir
quando essa referência é usada; adicionar uma população não prova maior acurácia.

Componentes de **0,01% até menos de 1%** aparecem em **Trace**, sempre ao final.
O limiar usa valores integrais; 1% exato continua na categoria principal.
Valores abaixo de 0,01% não são listados. Trace é apresentação, não confiança
estatística ou confirmação de uma origem. Abaixo de 1%, o arredondamento que
atingiria 1,00% é mostrado como `<1%`. O JSON preserva todos os pesos e categorias
originais; o CSV contém a categoria original em `section` e o grupo visual em
`report_section`. Nenhum peso é renormalizado ou transferido para outra origem.

Reprodução opcional das extensões:

```bash
python scripts/extend_slavic_references.py /path/to/ho_merged_plink
pip install pyliftover==0.4.1
python scripts/import_bulgarian_sephardic.py /path/to/geo_soft /path/to/hg18ToHg19.over.chain.gz /path/to/ho_merged_plink
```

As auditorias italianas v1.9/v1.12 ficam congeladas com seus hashes e configurações
históricas, sem serem reinterpretadas como validação do modelo v1.13. Os testes
usam simulações apenas para verificar implementação; não provam acurácia de
atribuições regionais em pessoas. Calculadoras externas servem como comparação,
sem que seus percentuais sejam usados como alvos de ajuste.


### Histórico: dois modelos Brasil e Trace abaixo de 0,50% (v1.14.0)

Na v1.14.0, a interface oferecia os dois modelos originais da tabela inicial. O primeiro é o
padrão e usa 220 ibéricos; não inclui as fontes Itália, Alemanha & Europa Central
ou Povos Eslavos & Polacos. O segundo mantém essas fontes e reduz o ibérico a
20 indivíduos modernos, em cinco grupos: Galícia HO (5) e adicionais DG (3),
Andaluzia HO (4), Extremadura HO (5) e adicionais DG (3).

O recorte reduzido é geográfico, replicável e inclui as coortes inteiras.
Não existem metadados que certifiquem amostras geneticamente puras ou ausência
individual de contribuições romanas, visigóticas ou francesas. Nenhum genoma é
selecionado por produzir um percentual pessoal desejado. Basco espanhol não é
usado como substituto de toda a diversidade ibérica nesse recorte reduzido.

Ambos usam o grupo Judeu Sefardita — MENA & Europa de 36 indivíduos descrito
acima, sem Druze. Os perfis atuais não oferecem Sefardita — Balcãs separado nem
um percentual sefardita ibérico indisponível. A restrição genealógica do antigo
pool misto persiste: referências de comunidades próximas não validam a
quantificação de uma origem específica em uma pessoa.

Trace agora reúne apenas componentes **0,01% ≤ valor < 0,50%**, no final.
Um componente de 0,50% exato fica em sua categoria original. O total de Trace
pode superar 0,50% pela soma de vários componentes individualmente inferiores
a esse limiar. Pesos integrais, categorias ancestrais e valores ocultos ficam
inalterados no JSON; não há renormalização. O CSV distingue `section` original
 e `report_section` visual. Arredondamentos que atingiriam 0,50% são exibidos
como `<0,50%` quando o valor integral ainda está abaixo do limiar.

Trocar o seletor aplica o modelo imediatamente. Exportar/importar o modelo
sem imigrantes mantém suas exclusões e não reintroduz Itália ou eslavos.
Configurações personalizadas permanecem editáveis. Os presets antigos são
aposentados; as descrições de versões anteriores neste README são históricas.


### Referências por região e núcleo sefardita por modelo (v1.15.0)

No modelo sem imigrantes, os 220 ibéricos anteriores são particionados, sem
perdas nem duplicação, entre Basco (9), Galícia (8) e demais referências
espanholas (203). Canárias é acrescentada como uma fonte única (416), sem
combinar a coorte moderna com os dois canários HO de possível sobreposição.
A fonte usa o nome **Canárias**, pois ainda não há açorianos no painel.
Norte e sul de Portugal e o agrupamento completo Açores e Canárias aparecem
como indisponíveis no aplicativo e relatórios, sem percentual e sem serem
substituídos por espanhóis. Os demais espanhóis foram preservados para não
forçar toda afinidade ibérica às fontes Basco ou Galícia.

A separação regional é **experimental**: a coorte canária cobre apenas 4.291
marcadores com pelo menos 80% de chamadas; a interseção das fontes desse
modelo contém 3.460 SNPs antes dos filtros específicos do RAW. O aproveitamento
final depende também da harmonização e do espaçamento. Isso limita bastante
a precisão regional. Não há demonstração de ganho de acurácia individual.
A interface e o JSON registram essa limitação; nenhum genótipo ausente é imputado.

A busca por genótipos portugueses modernos identificou o estudo
[Pimenta et al. 2019](https://doi.org/10.1038/s41598-019-44121-6), cujos dados
portugueses são disponibilizados mediante solicitação aos autores. O estudo
[Mota-Vieira et al. 2025](https://doi.org/10.3390/cimb47080625) aborda variantes
cardiovasculares em açorianos e continentais e também disponibiliza dados
mediante solicitação; não fornece um painel autossômico genômico público
adequado a esta importação. Não foram enviados pedidos em nome de ninguém.
Isso não demonstra inexistência de outros conjuntos. Não se importam dados
antigos, frequências de poucos STRs, mtDNA ou Y como substitutos desses genomas.

No modelo com imigrantes, o núcleo sefardita passa de 36 para 14 indivíduos,
com duas coortes disponíveis explicitamente sefarditas (Turquia e Bulgária).
Bulgária é suplementar para não obrigar todos os SNPs à interseção do seu chip;
ela só contribui quando a cobertura local é suficiente. As fontes italiana,
alemã/centro-europeia e eslava/polonesa e os 20 ibéricos permanecem presentes.
O modelo sem imigrantes mantém o grupo sefardita amplo de 36.

`scripts/audit_sephardic_competition.py` compara quatro recortes (36, 14, 8 e 6)
em 16 populações reservadas, removendo os grupos e aliases do treino e usando
os mesmos loci entre candidatos para cada alvo. A receita base fica congelada
em `referencias/modelo_v115_historico.json`; resultados públicos em
`referencias/auditoria_competicao_sefardita.json`. A auditoria é de médias
populacionais por verossimilhança independente, **não de taxas individuais de
falso positivo nem de acurácia do HMM**. O recorte de 14 reduziu atribuições
cruzadas nos controles italianos, mas também reduziu a retenção nos controles
judaicos norte-africanos reservados. Portanto, não comprova que 14 seja um
mínimo estatístico nem que a inflação individual esteja resolvida.

Configurações antigas reconhecidas como padrões migram para o recorte
correspondente. Seleções personalizadas permanecem editáveis; trocar de
modelo limpa resultados antigos. Trace mantém o limiar estrito de 0,50%.


### Nomes peninsular/atlântico e nova busca portuguesa (v1.16.0)

As fontes regionais sem imigrantes usam os nomes:

- **Ibérico Penínsular — Basco** (9 bascos espanhóis).
- **Ibérico Penínsular — Galícia** (8 galegos).
- **Ibérico Penínsular — Espanholas provisórias** (203 referências preservadas
  até obter dados portugueses regionais adequados).
- **Ibérico Atlântico — Açores & Canárias** (416 canários; **referência parcial**).

A referência atlântica permanece em uma única fonte, conforme o agrupamento
solicitado, mas a descrição no aplicativo, HTML e PNG informa primeiro:
**Somente Canárias disponíveis; Açores ainda sem dados no painel.** O nome não
comprova representação dos Açores e não produz percentual açoriano separado.
**Ibérico Penínsular — Norte Portugal**, **— Sul Portugal** e o componente
**Ibérico Atlântico — Açores** aparecem como não estimados. Dados ausentes
não são apresentados como 0%. Os rótulos antigos migram sem alterar populações,
contagens, parâmetros ou pesos. A política sefardita v1.15 permanece vigente.

Foi renovada a busca por arquivos genômicos portugueses modernos. Além do
estudo de Pimenta et al. (Porto e Lisboa, acesso sob solicitação), foi localizado
[Kazemi et al. 2026](https://doi.org/10.64898/2026.05.28.26354351), preprint
com sequenciamento da **Portuguese Island Collection**, incluindo amostras dos
Açores, Madeira e Portugal continental. A declaração de dados informa acesso
mediante solicitação aos autores. A fonte
[Pato et al. 2013](https://doi.org/10.1002/ajmg.b.32160) também descreve acesso
com revisão via dbGaP/NIMH. A coleção NIMH 4442 lista pesquisa portuguesa
associada e explica o acesso controlado; isso é uma pista, sem confirmar que
os genótipos regionais desejados estejam disponíveis para este projeto.

O estudo original de Lopes et al. 2013 e seus suplementos públicos também foram
inspecionados; não foi obtida uma matriz genômica adequada com separação
regional. Porto/Lisboa ou a clínica de recrutamento não comprovam, por si só,
ascendência do norte/sul; Lisboa não substitui automaticamente Alentejo/Algarve.
O conjunto Franco-Cantabrian do Figshare não é português/açoriano, e os dados
portugueses antigos não foram usados como substitutos de portugueses modernos.
Nenhum contato externo ou pedido de acesso foi enviado. Nenhum novo genótipo
português ou açoriano foi importado nesta revisão. A busca não prova que todos
os conjuntos possíveis sejam fechados.

O registro em `referencias/referencias_ibericas_regionais.json` reúne fontes,
limitações e a condição para substituir as referências espanholas provisórias:
obter, harmonizar e verificar coortes autossômicas modernas com origem regional
portuguesa documentada. Basco e Galícia permanecem fontes próprias. A baixa
cobertura canária e a natureza experimental da separação regional continuam
explícitas. O modelo com imigrantes, a estimativa e Trace não foram alterados.


### Portugal em fonte única, mantendo o modelo funcional (v1.17.0)

A referência portuguesa solicitada passa a ser **Ibérico Penínsular — Portugal**,
sem subdivisões norte/sul. As antigas indicações regionais indisponíveis foram
substituídas por uma única indicação de Portugal não estimado. **Não há
portugueses importados nesta versão e não se atribui 0% ao componente ausente.**
Até obter dados portugueses adequados, a seleção atual de referências permanece
igual em ambos os modelos prontos, incluindo o grupo espanhol provisório. Nenhum
peso foi recalibrado e as contagens de genótipos permanecem iguais.

A busca sem restrição regional identificou uma alternativa concreta:
[Hernández et al. 2020](https://doi.org/10.1093/molbev/msz288), com 36 portugueses
modernos entre 142 participantes tipados em cerca de 2,5 milhões de SNPs. Os
arquivos estão no estudo **EGAS00001003901**, conjunto
[EGAD00010001783](https://ega-archive.org/datasets/EGAD00010001783). A página
descreve um acordo de acesso e solicitação ao comitê **EGAC00001001336**. Os
portugueses foram amostrados no sul; agregá-los como Portugal não provaria
representatividade nacional nem ausência de afinidades com MENA. Os genótipos
e metadados autorizados precisam ser obtidos antes de medir sua compatibilidade
com o painel atual. Não houve solicitação de acesso em nome de terceiros.

Outra fonte rastreada é [Bycroft et al. 2019](https://doi.org/10.1038/s41467-018-08272-w):
117 portugueses do POPRES, agrupados em nível de país, com acesso por dbGaP
**phs000145.v4.p2**. O estudo descreve uso autorizado; isso não significa que
os genótipos estejam abertos para download anônimo. O rastro CANDELA também
foi conferido sem obter uma matriz portuguesa compartilhável. Não foram usados
ibéricos espanhóis, coordenadas G25, STRs esparsos ou DNA antigo sob o nome de
referência portuguesa moderna.

O registro de fontes, acessos e limitações fica em
`referencias/referencias_ibericas_regionais.json`. A troca futura do grupo
espanhol provisório depende da obtenção e harmonização desses dados; nenhuma
substituição estatística foi realizada nesta revisão.


### Agrupamento peninsular único e apresentação simplificada (v1.18.0)

O modelo sem imigrantes retorna ao agrupamento único de 220 referências
peninsulares, com o nome **Ibéricos Peninsulares — Portugal & Espanha**.
Basco, Galícia e demais referências deixam de aparecer como fontes separadas.
O modelo com imigrantes usa o mesmo nome de agrupamento e mantém seu recorte de
20 referências. A seleção sefardita permanece em 36 sem imigrantes e 14 com
imigrantes, com as demais fontes e Trace preservados.

O nome funciona como um agrupamento geográfico do relatório. Não altera a
identidade das amostras: as populações efetivamente medidas, contagens e
procedências continuam no catálogo, na descrição da fonte e no JSON. Os cartões
de regiões portuguesas pendentes e os avisos correspondentes foram retirados
da interface e dos novos relatórios. O registro técnico de buscas e fontes é
preservado para rastreabilidade, sem reescrever o histórico.

**Ibéricos Atlânticos — Açores & Madeira** fica como nome reservado. Nenhuma
fonte ou percentual com esse nome é produzido enquanto não houver referências
adequadas. A coorte canária foi retirada dos dois modelos prontos e continua
no catálogo com sua identidade original para seleções personalizadas. Canárias
não é reclassificada como Açores ou Madeira. Isso também remove a restrição de
cobertura imposta por essa coorte ao antigo modelo regional.

Configurações reconhecidas das versões regionais migram automaticamente:
reúnem as três partes peninsulares e retiram a fonte canária, sem duplicar
indivíduos nem conservar resultados antigos como se fossem novos. Configurações
personalizadas com populações diferentes continuam editáveis. O HMM usa as
fontes atuais na próxima análise; nenhum percentual é transferido manualmente.


### Escopo ampliado de haplogrupos (v1.19.0)

A análise paterna inclui agora uma referência **YFull v14** independente, com
42.041 ramos e 173.680 posições utilizáveis após filtros, além da ISOGG anterior.
A contagem de nós não é a quantidade de subclados que cada microarray consegue
resolver. As duas árvores são analisadas separadamente; o cabeçalho prefere o
ramo YFull quando sustentado, preservando ISOGG como comparação/retorno. Evidência
incompatível entre elas permanece inconclusiva. Não há fusão de nomenclaturas
por coincidência de letra ou nome. Os dois ajustes e posições de apoio ficam
no JSON. O algoritmo continua próprio, sem executar Yleaf.

No materno, a referência de 6.401 ramos foi preservada. Arquivos com 20–49 SNPs
informativos podem retornar somente um grupo amplo sustentado por três estados
independentes observados. Para resolução mais detalhada permanecem necessários
50 ou mais SNPs e suporte no caminho. A rCRS permanece a referência de bases e
coordenadas, mas os ancestrais comuns são calculados a partir da raiz biológica
mt-MRCA. Estados medidos iguais à rCRS também podem ser evolutivamente derivados;
isso não autoriza preencher posições ausentes.

A nova área **Haplogrupos — cobertura e suporte** mostra as linhagens, árvore,
SNPs informativos, alcance e comparação paterna. O cabeçalho permanece em negrito
no aplicativo, HTML e PNG. O cálculo autossômico e seus modelos não foram alterados.
Referências são distribuídas no repositório, com checksum verificado ao carregar;
não há chamada a servidores de classificação nem envio de RAW para terceiros.

Os testes usam perfis de referências públicas, mascaramento de posições e
conflitos sintéticos. Verificam implementação, preservação da ancestralidade
biológica em empates, não imputação de marcadores e comportamento de falha das
referências; não medem acurácia populacional ou probabilidade genealógica.
Fontes, licenças, filtros e instruções de reprodução estão em
[referencias/haplogrupos/README.md](referencias/haplogrupos/README.md).


### Resolução de clados e diagnóstico de marcadores ausentes (v1.20.0)

A classificação paterna corrige um veto excessivo: uma única chamada ancestral
isolada num ancestral não elimina automaticamente todo um caminho sustentado
abaixo dele. A tolerância é de somente uma posição em todo o caminho, preserva o
suporte independente mínimo do nó chamado e tem limite global de discordâncias.
Negativas múltiplas e linhagens rivais continuam impedindo chamadas incompatíveis.
A regra é geral e independe da pessoa, da ancestralidade autossômica e do nome
do haplogrupo. Os dados de referência e modelos autossômicos permanecem iguais.

A área de cobertura agora distingue a chamada sustentada de descendentes com
apenas um SNP positivo (`not_resolved`). Empates maternos mostram quais posições
não tipadas distinguem os candidatos. Posições ausentes continuam ausentes;
não se atribui a base de referência nem um subclado por expectativa. Esses
diagnósticos também ficam no JSON e não incluem RAWs no repositório.


### Brasil - Imigrantes Controlados (v1.21.0)

Terceira opção pronta, mantendo as 220 referências ibéricas e todas as fontes
não imigrantes do modelo sem imigrantes recentes, inclusive o grupo sefardita
(36), Ashkenazi (8), Norte da África, africanos subsaarianos e indígenas.
Os dois modelos anteriores e suas frequências permanecem inalterados.

| Fonte adicional | Coortes selecionadas | Indivíduos |
|---|---|---|
| Alemanha & Europa Central | Subamostra alemã fixa de GSE73996 (4), Czech.HO (10) | 14 |
| Península Itálica & Mediterrâneo | Lombardy (3), Campania (4) | 7 |
| Povos Eslavos & Polacos | Polish.DG (1), Ukrainian_Lviv.HO (3) | 4 |

As pequenas coortes italianas e eslavas são mantidas completas, sem seleção
por resultados pessoais. Os quatro alemães são selecionados pela ordenação
SHA-256 dos IDs públicos com semente fixa, independentemente de genótipos ou
estimativas. A receita está em `scripts/extend_controlled_immigrant_references.py`.
A subamostra é alternativa à população alemã completa, não constitui novos
participantes; a validação proíbe combinar ambas em qualquer fonte do mesmo
modelo. O total de perfis no catálogo inclui essa sobreposição declarada.
Os alelos e genótipos chamados são contados novamente a partir do PLINK
original, sem escalar as frequências da coorte completa. Os alemães continuam
opcionais: só complementam loci adequadamente medidos, com cobertura
obrigatória definida pelos tchecos; dados ausentes não são imputados.

Este recorte oferece uma comparação com maior diversidade ibérica e menor
número de indivíduos de referência imigrantes. Contagem de referências não é
prior, teto de percentual nem estimativa da geração de um ancestral. Coortes
menores podem aumentar ruído e perder representatividade. Não há validação
que torne este preset específico para tataravós ou assegure maior acurácia.
O modelo é preservado ao importar JSON, recarregar a sessão ou trocar idioma.
Trace continua estritamente abaixo de 0,50%, sem alteração de pesos.


### Referências brasileiras, Senegâmbia e revisão Ashkenazi (v1.22.0)

Nos três modelos prontos, Indígenas Americanos passa de 32 para 44 indivíduos,
com a adição da coorte Karitiana completa (12). Suruí (8), Pima (14) e Mixtec
(10) permanecem. Há um único cluster indígena; 20 dos 44 indivíduos são de
populações brasileiras. Não são inventadas referências Macro-Jê ou tribos
não presentes no painel, nem fixados percentuais indígenas.

Senegâmbia & Mandingas (EN: Senegambia & Mandinka; ES: Senegambia y Mandinga)
é uma fonte subsaariana separada com os 17 Mandenka disponíveis. Não inclui
Fulani nem referências norte-africanas. Esse recorte documenta a seleção de
uma coorte; não certifica ausência absoluta de contribuições ancestrais
norte-africanas e não impõe teto ao resultado. Os modelos têm 11, 14 e 14
fontes, respectivamente. Os SNPs disponíveis continuam sujeitos à cobertura.

Ashkenazi mantém as oito referências reais. A revisão adiciona ao diagnóstico
judaico as variações, em pontos percentuais, de cada fonte ao retirar
Ashkenazi, sempre nos mesmos SNPs. Isso explicita a competição entre fontes
sem transferir automaticamente um componente Ashkenazi para sefardita ou
ibérico. Uma diferença entre calculadoras não comprova qual valor é correto.
Sem o RAW correspondente, um resultado individual não é reproduzível apenas
pela imagem. Não foram criados tetos nem escolhidas referências para atingir
percentuais de uma pessoa.

A auditoria pública `auditoria_nativos_senegambia_ashkenazi.json`, reproduzida
por `scripts/audit_native_senegambia_ashkenazi.py`, compara os três modelos
antes/depois em dez grupos de referência deixados de fora do ajuste. As seis
comparações de cada alvo usam exatamente os mesmos SNPs. Esses ajustes de
médias populacionais medem atribuição cruzada condicionada às fontes, não
taxas de falso positivo de indivíduos nem a acurácia do HMM. As receitas
anteriores estão congeladas em `modelo_v121_historico.json`.

A auditoria detectou pesos Ashkenazi diferentes de zero em alvos ibéricos e
italianos deixados de fora do treino. As adições Karitiana/Mandenka não
eliminaram essa atribuição cruzada; não são apresentadas como correção do
componente judaico. O relatório identifica explicitamente a sobreposição de
referências na descrição Ashkenazi, em PT/EN/ES. A confirmação e avaliação de
um resultado individual exigem o RAW e análises adicionais; os pesos originais
são preservados.


### Península Ibérica e competição regional (v1.23.0)

Nos três modelos, o nome atual é **Península Ibérica** (EN: Iberian Peninsula;
ES: Península ibérica). Importações com o nome anterior são normalizadas sem
alterar as populações ibéricas, as frequências ou a cobertura (220, 20 e 220).
Não são adicionados avisos sobre Portugal na interface.

Os modelos sem imigrantes e controlado passam do grupo sefardita amplo (36)
ao mesmo núcleo já usado no modelo com imigrantes: **Turquia 8 + Bulgária 6**.
Ashkenazi permanece separado (8). Os grupos judaicos norte-africanos continuam
no catálogo e na comparação ampla de sensibilidade, sem entrar automaticamente
nos presets. Esta escolha geográfica reduz a diversidade do grupo e pode
perder sensibilidade; não constitui um teto nem calibração de percentual para
uma pessoa. A cobertura continua obrigatória para Turquia e suplementar para
Bulgária. Configurações judaicas personalizadas são preservadas.

O diagnóstico **Comparar Senegâmbia** ajusta três cenários nos mesmos SNPs:
padrão, sem Mandenka e com uma fonte Mende adicional. Essa fonte tem apenas
um indivíduo e serve exclusivamente como controle experimental. Não entra
nos modelos prontos nem substitui Mandenka silenciosamente. O JSON registra
fontes, cobertura, pesos e identidade dos loci de cada cenário.
A coorte Mandenka continua com 17 referências: a comparação entre calculadoras
não demonstra, sozinha, que essa estimativa está inflada, nem justifica impor
um teto. Não há reprodução individual sem o RAW correspondente.

`auditoria_competicao_regional_v123.json` e
`scripts/audit_regional_competition_review.py` comparam as versões 1.22/1.23
em 60 ajustes de médias populacionais deixadas fora do treino, nos mesmos SNPs
por alvo. O núcleo compacto diminuiu a atribuição cruzada judaica nos alvos
ibéricos dos modelos sem imigrantes/controlado, mas também reduziu o sinal no
alvo judaico turco excluído do treino. Isso documenta uma troca de sensibilidade,
não acurácia individual ou confirmação de que resultados devem atingir uma
faixa determinada. A receita anterior fica em `modelo_v122_historico.json`;
a auditoria da v1.22 passa a ler essa receita congelada para reprodução.


### Grupo sefardita intermediário e subamostra Mandenka (v1.24.0)

Somente o modelo **Brasil - Sem Amostras de Imigrantes Recentes** troca o
núcleo sefardita de 14 pelo grupo intermediário de 20 e amplia Norte da África
para Moroccan + Mozabite (31). Os modelos com imigrantes e controlado mantêm
seus grupos sefarditas (14) e norte-africanos (10). Os 220/20/220 ibéricos,
44 indígenas e outras fontes permanecem com as mesmas populações.

A comparação de 108 ajustes de médias populacionais, em
`auditoria_sefardita_intermediaria_na_v124.json`, avalia quatro grupos judaicos
(14, 20, 21 e 23) e três seleções norte-africanas. Cada alvo deixado fora do
treino usa os mesmos SNPs em todos os candidatos. O grupo intermediário
recupera diversidade frente ao núcleo de 14, mas aumenta algumas atribuições
cruzadas a populações não judaicas. Moroccan + Mozabite amplia a representação
da fonte norte-africana; não elimina sobreposição nem constitui uma escolha
universalmente superior. A receita é reproduzida por
`scripts/audit_intermediate_jewish_na.py`, com a base congelada em
`modelo_v123_historico.json`. Não são usados percentuais pessoais como metas.

Nos três modelos, Senegâmbia & Mandingas passa de 17 para **8 Mandenka reais**.
A receita `scripts/extend_mandenka_subset.py` confere o hash do BED original,
todos os marcadores e alelos, e reproduz exatamente as contagens da coorte
original de 17 antes de importar a subamostra. Os oito indivíduos são definidos
por ordenação SHA-256 dos IDs públicos normalizados com semente fixa,
independentemente de genótipos ou resultados. Recontam-se apenas os genótipos
observados; nada é escalado ou imputado. A subamostra não corresponde a novos
participantes independentes e é proibida junto com sua população original.
A soma de perfis do catálogo inclui essa sobreposição declarada.

Menos indivíduos podem aumentar ruído; esta alteração não funciona como prior
nem garante menor peso Senegâmbia. O diagnóstico agora compara quatro cenários
nos mesmos SNPs: subamostra, omissão, controle Mende (um indivíduo) e coorte
completa (17). Mende e as coortes alternativas não entram silenciosamente no
relatório principal. O diagnóstico judaico do modelo 1 compara os grupos
20/36/14 e o controle sem Ashkenazi, sem redistribuir pesos automaticamente.

A migração do modelo sem imigrantes exige reconhecer sua receita anterior
completa; escolhas personalizadas de populações são preservadas. A receita
Mandenka padrão é atualizada nos três modelos. Os arrays originais permanecem
inalterados e duas auditorias históricas foram reproduzidas exatamente antes
da atualização do hash do painel.


### Somente Moroccan nos três modelos (v1.24.1)

Norte da África volta a usar exclusivamente `Moroccan.HO` (10 indivíduos)
nos três modelos prontos. A combinação Moroccan + Mozabite da v1.24.0 é
normalizada ao importar ou atualizar a fonte padrão. Uma seleção personalizada
com apenas Mozabite permanece editável. As fontes sefarditas continuam com
20 referências no modelo sem imigrantes e 14 nos outros dois. As demais
fontes, o painel de genótipos e as auditorias históricas são preservados.

### Competição entre referências europeias (v1.25.0)

O diagnóstico **Comparar referências europeias** testa, nos mesmos loci, o
modelo atual, cada ampliação separada, a combinação e controles sem Ashkenazi.
Os três presets são preservados. A comparação inclui uma alternativa central
com 107 Toscani in Italia e sete referências da Emília, e outra com oito
Toscani previamente selecionados por SHA-256 dos IDs públicos e as mesmas sete
referências da Emília. Nenhum indivíduo é escolhido por resultado pessoal,
componentes ancestrais ou alegada pureza genética. A subamostra e a coorte
completa nunca entram juntas no modelo.

O modelo alternativo para download usa 22 alemães documentados no GSE73996
e dez tchecos, 15 referências da Toscana/Emília e 26 eslavos/poloneses. A
referência polonesa propriamente dita continua com apenas um indivíduo; os
demais pertencem a populações ucranianas e bielorrussas. A ampliação usa dados
existentes, não novos doadores ou SNPs imputados. Os oito Toscani não são
novos participantes independentes dos 107. A importação preserva a receita
alternativa, seus 220 ibéricos e as escolhas personalizadas.

As referências alemãs medem apenas parte dos loci do painel; nos demais, o
grupo Alemanha & Europa Central usa os tchecos. Um segundo experimento exige
chamadas alemãs observadas e apresenta seu par com/sem Ashkenazi em uma
tabela separada. O hash dos loci precisa ser idêntico dentro de cada
experimento. Resultados entre as duas tabelas não são comparações controladas
pelos mesmos marcadores. Omissão aparece como ausente, nunca como 0%.

`referencias/auditoria_competicao_europeia.json` contém 30 ajustes públicos
de frequências, reproduzíveis com `python scripts/audit_european_competition.py`.
Cada população alvo e suas subamostras são excluídas das fontes. Essas médias
não validam o HMM individual nem fornecem acurácia ou probabilidade genealógica.
A coorte toscana completa aumenta a retenção de alguns controles italianos,
mas também aumenta a atribuição italiana em controles ibéricos: reduzir o
coeficiente Ashkenazi isoladamente não demonstra melhora. Os controles
servem para expor essa sensibilidade. Não há teto, penalização especial ou
redistribuição automática de pesos judaicos.

Proveniência e contexto: [Coriell — Toscani in Italia](https://www.coriell.org/1/NHGRI/Collections/HapMap-Collections/Toscani-in-Italia-TSI)
descreve origem próxima a Florença e pelo menos três avós toscanos declarados;
a coorte não representa toda a Itália. [GEO GSE73996](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73996)
documenta a fonte alemã e os dados PLINK. O estudo
[Orchestra, Nature Communications 2025](https://www.nature.com/articles/s41467-025-59936-3)
mostra como a ausência de uma referência europeia pode produzir atribuições
a populações próximas; isso não permite concluir o destino verdadeiro de um
coeficiente numa pessoa específica.

As auditorias históricas preservam seus hashes e resultados originais. A
remoção apenas da nova coluna toscana reconstrói o NPZ anterior byte por byte;
o teste verifica seu SHA-256, registrado como `tuscan_subset.parent_panel_sha256`.

### Restrição da fonte italiana na revisão (v1.25.1)

O modelo alternativo para download deixa de usar Toscana/Emília (15) e
restaura o conjunto italiano anterior do modelo controlado: Lombardia (3) e
Campânia (4), mantendo os 22 alemães + dez tchecos e os 26 eslavos/poloneses.
Essa receita é uma alternativa mais restrita; não é apresentada como
comprovadamente mais precisa. Não há teto, desconto nem redistribuição manual
do percentual italiano. A restauração mantém exatamente as contagens já
existentes. A coorte toscana completa e a alternativa de 15 continuam somente
como controles opcionais, sem entrar no modelo para download.

O diagnóstico passa a ter dez cenários amplos. O par separado com chamadas
alemãs observadas usa agora a receita de italiano restrito com/sem Ashkenazi.
A auditoria pública passa de 30 para 40 ajustes, preservando a exclusão de
alvos e subamostras e os mesmos loci por alvo. A importação da nova receita
preserva os 220 ibéricos e as fontes escolhidas. Os três presets do aplicativo
permanecem iguais; a versão online não é publicada por essa alteração local.

### Controle do sinal Ashkenazi (v1.25.2)

O painel **Controlar sinal Ashkenazi** preserva todas as fontes não judaicas,
incluindo o italiano restrito. Compara a receita sefardita atual, os grupos de
20 e 36 e um controle sem Ashkenazi nos mesmos SNPs. Uma referência omitida
continua ausente, sem ser tratada como estimativa de 0%. Não há seleção de
receita por produzir menor peso Ashkenazi, teto, desconto ou redistribuição
manual. O relatório mantém a distinção entre afinidade e origem confirmada.

A auditoria pública `auditoria_controle_ashkenazi.json` tem 48 ajustes de
frequências: oito médias populacionais e oito indivíduos Ashkenazi deixados
fora do treino, cada qual comparado com três receitas sefarditas. Os tipos de
alvo são resumidos separadamente. Não são taxas de falsos positivos do HMM
individual, limites percentuais de detecção ou probabilidade genealógica.

`python scripts/audit_ashkenazi_control.py /caminho/ho_merged_plink` reproduz a
auditoria a partir da fonte pública original. O código exige hash do BED,
mesmos marcadores/alelos e reprodução exata das contagens dos oito Ashkenazi.
As famílias `Ignore_*` não entram no cálculo. Cada controle individual exclui
o próprio alvo das contagens Ashkenazi. A função de diagnóstico também permite
avaliar o RAW privado com os oito painéis temporários de sete referências,
retirando todas as oito pessoas em sequência, sem escolher uma exclusão pelo
percentual produzido. Os painéis temporários registram seus próprios hashes e
o painel original; nenhum genótipo individual é gravado no aplicativo.

As faixas obtidas por trocar referências medem sensibilidade, não intervalos
de confiança. Convergência numérica e um coeficiente menor não validam origem
Ashkenazi. Os presets e o modelo italiano restrito para download permanecem
iguais.

### França, restrição italiana e haplogrupos localizados (v1.26.0)

Os modelos 2 e 3 recebem a fonte **França**, com os nove indivíduos da
Bretanha francesa (`French_Brittany.HO`). O modelo 1 continua sem essa fonte.
A auditoria pública `auditoria_franca_italia_v126.json`, reproduzida por
`python scripts/audit_france_italy.py`, compara duas coortes francesas e quatro
receitas italianas em dez alvos deixados fora do treino, totalizando 80 ajustes.
Os alvos e suas subamostras são excluídos. Todos os candidatos usam os mesmos
marcadores por alvo. A dissimilaridade francesa com alemães e tchecos também
usa o mesmo conjunto de SNPs nos quatro pares.

A Bretanha apresentou maior dissimilaridade das referências alemãs e menor
atribuição francesa nos controles alemães que a coorte francesa geral. Isso
motivou a escolha regional; não garante separação nacional ou genealogia
francesa. A fonte não recebe indivíduos alemães. A Itália passa a usar apenas
Lombardia (3) + Campânia (4) nos dois modelos. O conjunto restrito reduziu
algumas atribuições cruzadas, com perda de sensibilidade em alguns controles
italianos; não há teto percentual ou alegação de maior precisão universal.

O padrão Ashkenazi mantém oito pessoas. A omissão da referência 6 fica
disponível como **controle experimental** e modelo opcional para download,
com as contagens observadas dos outros sete, sem novos participantes nem
imputação. `scripts/import_ashkenazi_omission.py` reproduz a importação.
A amostra retirada não apresentou falha de leitura estabelecida; a retirada
não é um filtro de qualidade nem garante reproduzir um percentual anterior.
Os presets não escolhem uma exclusão para coincidir com o resultado de uma
pessoa. Pai e subamostra nunca podem aparecer juntos no mesmo modelo.

Configurações reconhecidas da v1.25.2 recebem França e a Itália restrita ao
migrar. Modelos atuais explicitamente editados preservam a retirada manual
de França e outras escolhas. `modelo_v1252_historico.json` congela as receitas
anteriores para reproduzir as auditorias históricas. A remoção das duas novas
colunas experimentais reconstrói o painel original byte por byte em ordem C.

Em português, os cabeçalhos passam a **Haplogrupo paterno** e
**Haplogrupo materno**, em negrito, no HTML e na imagem. Inglês e espanhol
recebem seus próprios rótulos; a estrutura de dados dos haplogrupos é mantida.

### França em modelo separado (v1.26.1)

O quarto modelo, **Amostras imigrantes controladas (Outlier Brasileiros)**,
é a cópia exata do modelo 3 da v1.26.0, com França. Nos modelos 2 e 3, apenas
a fonte França foi removida. O modelo 1, as demais fontes dos modelos 2/3,
as referências Ashkenazi e italianas, os parâmetros e o painel de contagens
permanecem iguais. O nome do novo modelo não implementa detecção automática
de outliers.

`modelo_v1260_historico.json` registra as receitas anteriores. Sessões
reconhecidas dos modelos 2/3 são migradas pela seleção do preset; escolhas
personalizadas e configurações explicitamente importadas continuam editáveis.

### Quinta opção e leitura paterna GRCh38 (v1.27.0)

**Brasil - Imigrantes Supercontrolados (experimental)** parte do modelo 3,
sem França, e usa os seguintes tamanhos reais:

| Fonte | Modelo 3 | Modelo 5 |
|---|---:|---:|
| Península Ibérica | 220 | 220 |
| Itália | 7 | 4 (2 Lombardia + 2 Campânia) |
| Alemanha/Europa Central | 14 | 6 (4 alemães + 2 tchecos) |
| Eslavos/Polacos | 4 | 2 (1 polonês + 1 ucraniano de Lviv) |
| Ashkenazi | 8 | 4 |

As demais fontes, parâmetros e os primeiros quatro modelos não mudam.
`scripts/extend_restricted_subsets.py` reconta os genótipos observados no BED
público original, verifica todas as contagens das coortes parentais e seleciona
IDs por SHA-256 com seed publicado, sem consultar genótipos, resultados pessoais
ou o coeficiente desejado. Nenhuma referência foi diagnosticada como inadequada
por esse procedimento. São subconjuntos das mesmas pessoas, não novas amostras;
o validador impede combinar o pai ou outra vista da mesma coorte.

Coortes menores aumentam a variabilidade das frequências e não garantem
coeficientes menores ou maior exatidão. O preset é uma análise de sensibilidade,
sem pisos, tetos, multiplicadores, redistribuição ou calibração para a imagem de
um teste comercial. A versão anterior está em `modelo_v1261_historico.json`.

A opção **Analisar somente haplogrupos · GRCh37/GRCh38** usa o RAW já carregado.
A leitura paterna agora também aceita GRCh38 usando **198.158 correspondências**
independentes de posições, extraídas das tabelas oficiais hg19/hg38 do Yleaf no
snapshot já fixado. O script `scripts/extend_y38_coordinates.py` exige identidade
de nome do SNP, ramo, alelo ancestral e derivado e correspondência um a um nas
duas direções; conflitos e posições desconhecidas são excluídos. O arquivo de
referência e as fontes têm SHA-256 no manifesto. Não se aplica um deslocamento
fixo de coordenadas nem se converte o genoma inteiro.

As árvores continuam ISOGG e YFull v14 (42.041 nós), com os mesmos requisitos
de múltiplos SNPs independentes. A expansão é do formato/build aceito, não uma
promessa de subclados novos para o mesmo RAW GRCh37. O cálculo autossômico e a
leitura materna continuam exigindo GRCh37. Cabeçalhos explicitamente GRCh38
ativam o mapeamento paterno; declarações contraditórias são rejeitadas. O JSON
registra build de entrada, posições aproveitadas, desconhecidas e incompatíveis.

### Modelo 5 mais restrito e cabeçalho compacto (v1.27.1)

O quinto modelo agora usa uma referência Ashkenazi, os quatro alemães já
controlados (sem os dois tchecos) e uma referência polonesa (sem Lviv).
A Itália permanece exatamente em quatro referências: duas da Lombardia e duas
da Campânia. Os modelos 1–4 e as demais fontes do modelo 5 foram preservados.
A amostra Ashkenazi é a primeira da mesma ordenação pública por SHA-256 usada
na versão 1.27.0; não foi escolhida para obter um percentual menor. O novo
subconjunto foi recontado no BED público e verificado contra a coorte completa.

Sem o complemento tcheco, a cobertura obrigatória da fonte Alemanha fica
restrita aos SNPs observados nas referências alemãs. O número de SNPs comuns
pode cair. As coortes de uma pessoa têm frequências especialmente instáveis;
os alertas de ajuste e metadados completos continuam nos resultados.

O cabeçalho visual de HTML e PNG agora contém somente o nome e a linha em
negrito dos haplogrupos. Foram retirados a marca com “modelo exploratório”, a
frase de composição e a linha de SNPs/autossomos/HMM. Os metadados de método
e cobertura continuam no JSON. O espaçamento da imagem foi compactado.

Configurações e sessões da versão 1.27.0 que correspondam exatamente ao antigo
modelo 5 migram para o novo; escolhas de populações personalizadas são mantidas.
A receita anterior fica em `referencias/modelo_v1270_historico.json`.

### Sexto modelo sem imigrantes, com indígena/judaico controlado (v1.28.0)

**Brasil - Sem Imigrantes & Indigena/Judeu Controlado** é uma cópia do modelo 1
com somente três mudanças nas fontes:

| Fonte | Modelo 1 | Modelo 6 |
|---|---:|---:|
| Indígenas Americanos | 44 (Suruí, Karitiana, Pima e Mixtec) | 8, somente Suruí |
| Judeu Sefardita — MENA & Europa | 20 | 14, Turquia 8 + Bulgária 6 |
| Judeu Ashkenazi | 8 | 1, o mesmo subconjunto fixo do modelo 5 |

Os 220 ibéricos, todas as fontes africanas e Norte da África são idênticos ao
primeiro modelo. Não inclui fontes italianas, alemãs, eslavas ou francesas.
Bulgária permanece um suplemento opcional aos SNPs bem medidos, e Turquia
continua obrigatória no grupo sefardita. Nenhuma contagem foi alterada: o sexto
modelo utiliza somente coortes públicas já presentes no painel. Os primeiros
cinco modelos não mudaram; a receita anterior está em `modelo_v1271_historico.json`.

O nome descreve a seleção de referências e não confirma ausência de imigração
recente ou origem judaica. Suruí não representa toda a diversidade indígena
brasileira. Os recortes medem sensibilidade: amostras menores não garantem
percentuais menores nem maior exatidão; não há limites ou redistribuição de pesos.
As escolhas sobrevivem à exportação/importação JSON e às mudanças de idioma.

### Traço em português e revisão do modelo 6 (v1.29.0)

O modelo 6 agora combina **Suruí (8) e Karitiana (12)**: duas coortes indígenas
brasileiras, sem Pima ou Mixtec. O grupo sefardita usa somente o **núcleo turco
já obrigatório (8)**; o suplemento búlgaro foi retirado. Ashkenazi continua em
uma referência, e todas as demais fontes e os cinco primeiros modelos são
idênticos à versão 1.28.0. O painel de contagens não mudou.

O recorte foi definido por identidade das coortes e papel de núcleo/suplemento,
antes de observar os coeficientes pessoais. Não se escolhem indivíduos ou modelos
por produzir um percentual desejado. São testes de sensibilidade, sem pisos,
tetos ou redistribuição. Suruí e Karitiana não representam toda a diversidade
indígena brasileira. Uma afinidade com uma referência judaica não confirma
ancestralidade judaica. O modelo sem fontes italianas não reproduz diretamente
um painel que as inclua; uma comparação com Itália é apenas um diagnóstico.

Sessões e JSONs com a receita padrão exata do modelo 6 da versão 1.28.0 migram
para a nova; fontes personalizadas são preservadas. A receita antiga está em
`referencias/modelo_v1280_historico.json`.

Em português, **Traço** aparece em todos os modelos, interface, HTML, PNG,
notas e coluna de seção do CSV. Inglês conserva **Trace**. O JSON preserva as
categorias de origem e identifica a legenda traduzida em `display_policy`.
A chave interna `Trace`, os limites de 0,01/0,50% e os valores não mudaram.

### Haplogrupos com maior destaque (v1.29.1)

A linha dos haplogrupos usa 22 px no HTML e 20 px em telas pequenas, com
negrito e contraste escuro. O PNG passa de 10 para 14 pt, com quebra de linha
e altura do cabeçalho ajustadas para evitar sobreposição. As referências,
os cálculos, os seis modelos e os percentuais permanecem iguais.

### Marca yAdmixture no cabeçalho (v1.30.0)

O cabeçalho do relatório HTML/PNG exibe **yAdmixture** no canto superior direito:
`y` amarelo (`#F2C300`) e `Admixture` verde (`#16834A`). O nome ocupa a coluna
esquerda e os haplogrupos mantêm a linha inteira abaixo. No HTML, a marca se
adapta a telas pequenas; no PNG, nomes longos quebram antes da área da marca.
O título da página passa a yAdmixture. As referências e os cálculos não mudaram.

### Marca roxa e downloads sem linhas de referências (v1.30.1)

A marca yAdmixture passa a usar roxo (`#7C3AED`) em todas as letras. Em português,
a categoria é apresentada como **África Subsaariana** em todos os modelos.
Os identificadores internos das fontes e os cálculos continuam iguais.

Os downloads HTML/PNG mostram os nomes e percentuais sem as linhas de quantidade
e lista de referências. A imagem fica mais compacta. A visualização no aplicativo
conserva essas informações para consulta; arquivos de dados/modelo preservam
metadados técnicos e as populações usadas. As categorias do CSV são traduzidas
para o idioma do relatório. Nenhum percentual ou haplogrupo foi recalculado.

### v1.31.0 — referências brasileiras e caçadores-coletores simplificados

Os seis modelos agora usam exclusivamente as duas coortes indígenas brasileiras
modernas verificadas no painel: Suruí (8) e Karitiana (12), total de 20 indivíduos.
Pima e Mixtec foram removidos dos presets, mas permanecem disponíveis no
catálogo para modelos personalizados. O relatório na tela resume a referência
como **Indígenas Brasileiros**, mantendo os IDs e as contagens no JSON de auditoria.
Para África Central permanece somente a população Mbuti (10) e para África
Austral somente Ju|'hoan North (5), sem Biaka e Khomani nos presets. Cada grupo
africano conserva todos os indivíduos da população selecionada; não é um
único indivíduo. A matriz de contagens não foi modificada.

A revisão não adicionou novas coortes: Xavante, Guarani, Zoró, Apalaí, Arara e
Urubu Kaapor são candidatos documentados em [Skoglund et al. (2015)](https://doi.org/10.1038/nature14895),
mas dependem de autorização de acesso e uso; o projeto IAGDP também oferece
dados sob [acesso controlado](https://ega-archive.org/dacs/EGAC50000000368).
As fontes, restrições e status ficam em `referencias/pesquisa_fontes.json`.
Não se substituíram coortes modernas por genomas antigos ou coordenadas simuladas.
Suruí e Karitiana não representam toda a diversidade indígena brasileira.
Os pesos podem mudar devido às referências, não há ajuste para forçar percentuais.
A receita anterior está em `referencias/modelo_v1301_historico.json`; as receitas
padrão reconhecidas migram para a nova seleção e escolhas personalizadas são
preservadas.

### v1.32.0 — frequências amazônicas abertas

[André M. Ribeiro-dos-Santos et al. (2020)](https://doi.org/10.3389/fgene.2020.548507),
Supplementary Table 1 ([Figshare, CC BY 4.0](https://doi.org/10.3389/fgene.2020.548507.s012)),
publicou frequências alélicas por população a partir de exomas de 58 pessoas.
A tabela adaptada e orientada ao alelo A1 contém 1.093 SNPs que coincidem
exatamente em rsID, cromossomo, posição GRCh37 e par de alelos.
O arquivo `referencias/amazon2020_manifest.json` registra a licença, hashes,
contagens e regras. Não há genótipos individuais nessa extensão. A fonte
original de sequenciamento é ENA PRJEB35045.

| População do estudo | Participantes | SNPs alinhados | Uso |
|---|---:|---:|---|
| Asurini do Koatinemo | 5 | 1093 | padrão |
| Arara / Arara do Iriri | 6 | 826 | padrão |
| Araweté | 6 | 1092 | padrão |
| Kayapó / Xikrin | 8 | 1093 | padrão |
| Wajãpi | 5 | 1052 | padrão |
| Zo'é | 5 | 1052 | padrão |
| Asurini do Trocará | 16 | 1093 | experimental, opcional |
| Awá-Guajá | 7 | 1052 | experimental, opcional |

Os dois últimos agregados contêm participantes sinalizados na
[lista de controle dos autores](https://github.com/andremrsantos/paper-sa-population/blob/master/data/admixed.txt).
Não é possível retirá-los de médias publicadas; por isso as duas coortes
ficam fora dos padrões (podem ser selecionadas no editor). Isso não é um juízo
sobre identidade indígena. Por padrão há 20 genótipos de referência e seis
coortes complementares provenientes de 35 participantes; oito estão cadastradas.
As frequências da tabela são arredondadas e não reportam os denominadores
por SNP. A cobertura é determinada somente pelas contagens originais.
Em um locus, cada frequência publicada e presente recebe peso conservador de
duas unidades de alelo efetivo na combinação com as contagens observadas.
A fórmula é (A1 + 0,5 + 2*soma(AF)) / (2*chamados + 1 + 2*m), onde m é o
número de frequências complementares presentes. Peso efetivo não significa
contagem real de alelos. Ausência de variante na tabela não vira frequência zero.
A extensão é esparsa (exoma, 3,9% dos loci-base) e não equivale à importação
de genomas completos; o impacto na estimativa varia com o RAW.
Não se selecionaram referências em função de percentuais individuais desejados.
O importador reproduz a tabela com `python scripts/import_amazon_frequency_supplement.py TABLE.xlsx`
(requer openpyxl). A receita 1.31.0 está preservada em
`referencias/modelo_v1310_historico.json`. Os dados derivados mantêm a licença CC BY 4.0.

### v1.33.0 — composição dark e índice de semelhança

O relatório usa o cabeçalho `Nome no relatório — yAdmixture`, com a marca
lilás junto do nome. PNG e HTML baixados são sempre escuros, independentemente
da preferência de tema do aplicativo. Os percentuais, as faixas continentais,
a ordem e os haplogrupos permanecem como antes. O HTML ao vivo segue Dark/Light.

A linha ✦ Índice de semelhança abaixo de cada componente indica **ordem
relativa entre as referências comparadas**, não uma decomposição percentual
adicional. Azul = maior, amarelo = intermediária, vermelho = menor, cinza =
sem classificação (incluindo referência única). O índice geral ibérico
permanece neutro ("Península Ibérica") até existirem referências portuguesas
regionais adequadas. Para a fonte italiana, compara Norte da Itália, Campânia,
Calábria e Sicília, já presentes no catálogo; não acrescenta essas coortes
ao HMM de ancestralidade. Outras fontes usam seus próprios grupos selecionados.
As médias amazônicas publicadas são complementos da estimativa principal;
não recebem classificação com genótipos de cobertura muito mais ampla.

**Cálculo exploratório:** aproveita os SNPs harmonizados e espaçados do HMM
já ajustado e mantém os pesos da mistura e as demais fontes fixos. Para cada
SNP, remove a emissão focal da distribuição posterior dos estados diploides,
obtendo a distribuição preditiva contextual. Condiciona aos estados em que
pelo menos um homólogo tem a fonte em análise. Substitui a frequência dessa
fonte pela frequência de cada coorte candidata e calcula a verossimilhança
do genótipo. O escore é a média de log-verossimilhança ponderada pela
probabilidade contextual de presença da fonte, usando exatamente os mesmos
SNPs para todas as coortes classificadas daquele componente. Exige cobertura
mínima configurada para cada coorte, 200 SNPs em comum, soma mínima de
probabilidades igual a 50 e pelo menos dois indivíduos por coorte classificada.
Coortes pequenas/sem cobertura ficam sem classificação; empates não são
separados artificialmente. Os limiares são heurísticos, não validados.
Não é um teste de parentesco, prova geográfica, probabilidade calibrada,
nem garantia de distinção entre subpopulações próximas. O próprio ajuste
global pode influenciar o contexto. Os escores, suporte, candidatos e SHA
dos SNPs comuns ficam no objeto `similarity` de `resultado.json`.

### v1.33.1 — índice de semelhança em escadinha

A hierarquia visual passa a ser componente → ✦ Índice de semelhança → lista
vertical recuada, uma população por linha, na ordem e nas cores calculadas.
A apresentação é a mesma no relatório ao vivo, HTML exportado e PNG.
As fórmulas, referências, percentuais, critérios de classificação e tema
escuro dos downloads não mudaram.

### v1.33.2 — legibilidade do relatório

Fontes ampliadas abaixo dos haplogrupos, especialmente nos índices e nomes
de populações, com espaçamento mais compacto para capturas em celular.
A legenda de cores e explicação do índice não aparecem mais no rodapé do
relatório ao vivo, PNG ou HTML; a explicação metodológica fica documentada
neste README e os dados de auditoria permanecem no resultado JSON.
A hierarquia, cores, referências e percentuais continuam inalterados.

### v1.34.0 — Norte da África controlado e nomes simplificados

Todos os seis presets passam a usar Moroccan.HO (10), mais as subamostras
Mozabite_Controlled3.HO (3 de 21) e Algerian_Controlled3.HO (3 de 7).
A origem é o BED HO v66 anteriormente fornecido pelo usuário, com SHA-256
validado antes da recontagem. A seleção fixa ordena hashes de identificadores
normalizados com uma semente predeterminada, sem dados de pessoas analisadas.
Mozabite não pode ser combinado com sua população original. Algerian é uma
subamostra da população de sete; a população completa não foi adicionada.
Nenhum genótipo individual ou identificador é exportado, apenas as contagens
agregadas. O arquivo base permanece idêntico; a extensão de contagens traz
seu próprio hash. Os dois complementos só entram em SNPs com cobertura
suficiente; Moroccan continua determinando a cobertura obrigatória. Isso
limita a influência nominal, mas não garante que a atribuição de ancestralidade
ou sobreposição com outras referências seja menor. Não houve ajuste para
percentuais-alvo.

Rótulos visuais: Judeus Sefarditas / Sephardic Jewish / Judíos sefardíes;
Europa em português. Os identificadores internos e JSON de auditoria
permanecem estáveis para compatibilidade. Modelos anteriores exatamente iguais
aos padrões migram; configurações customizadas permanecem disponíveis.

### v1.35.0 — Cone Sul — Modelo Colonial Padrão

Sétimo preset, disponível em português, inglês e espanhol. Preserva integralmente
os seis presets brasileiros, o NPZ base, o HMM e a apresentação escura.

| Fonte | Referências |
|---|---:|
| Península Ibérica — Espanha (Spanish, Andaluzia, Galícia) | 18 |
| Ibérico Insular (Canárias, Baleares, Menorca) | 9 |
| Golfo da Guiné (Yoruba 5, Esan 3) | 8 |
| Senegâmbia & Mandingas (Mandenka) | 3 |
| Bantos Ocidentais (Kongo 1, Ganguela 6) | 7 |
| Bantos Orientais (Quênia 3, Luhya 1) | 4 |
| Caçadores-coletores da África Central (Mbuti) | 3 |
| Caçadores-coletores da África Austral (Juǀ’hoan North) | 2 |
| Indígenas do Cone Sul (Chile 5, Argentina 5, Uruguai 1) | 11 |
| Norte da África (Marrocos 4, Mozabitas 3, Argélia 3) | 10 |
| Judeus Sefarditas (Turquia) | 4 |

As referências indígenas são **arqueológicas pré-coloniais**, não populações
modernas nem uma medida de “pureza”. Os rótulos de países indicam a localização
geográfica das amostras. Chile e Argentina usam cinco grupos documentados
cada, com um indivíduo por grupo selecionado por cobertura e hash fixo de ID;
Uruguai usa o único indivíduo independente de Rocha disponível no painel
(a outra amostra está marcada como parente). A amostra uruguaia tem baixa
cobertura, é opcional por SNP e permanece neutra no índice de semelhança.
Fontes: [Chile central](https://doi.org/10.1016/j.cell.2018.10.027),
[Patagônia chilena](https://doi.org/10.1073/pnas.1715688115),
[Argentina](https://doi.org/10.1038/s41586-025-09731-3) e
[Uruguai](https://doi.org/10.1093/pnasnexus/pgac047).
Os dados efetivamente usados vêm do BED HO v66 fornecido anteriormente,
validado pelo hash original. O importador reconta alelos sem usar um RAW-alvo
nem ajustar percentuais. Apenas contagens de referências são incorporadas;
nenhum RAW de usuário é publicado.

Os genótipos antigos estão codificados como pseudo-haploides no BED integrado;
cada chamada contribui uma observação alélica, não duas. Modelos contendo
esses dados usam exclusivamente transversões para reduzir possíveis efeitos
de dano antigo. O número de loci é menor que nos modelos brasileiros (2.526
loci candidatos com cobertura mínima de 80% no painel antes da filtragem
do RAW e do espaçamento); portanto o modelo é experimental, não validado
para genomas modernos do Cone Sul, e pode gerar resultados instáveis.
Não há referência moderna de Açores ou Madeira: Ibérico Insular usa apenas
ilhas espanholas. A ausência de fontes de imigrantes recentes não demonstra
que um usuário não tenha essas origens.

Todos os relatórios (tela, PNG, HTML) exibem no máximo três populações
por índice de semelhança, em ordem de afinidade quando há suporte.
O JSON preserva todos os candidatos e as métricas para auditoria.
O índice da Espanha usa as referências Spanish, Andaluzia e Galícia;
mede verossimilhança preditiva condicional, não porcentagem nem coeficiente
de correlação de Pearson.

Reprodução das extensões de contagens: execute
`python scripts/import_cone_sul.py /caminho/ho_merged_plink` usando o BED,
BIM e FAM originais. A extensão `referencias/cone_sul_counts.json` é
verificada pelo próprio hash e pelo hash do painel; os arquivos base e
as extensões anteriores não foram alterados.

### v1.36.0 — Cone Sul — Modelo Moderno (Imigrantes Controlados)

Oitavo preset. Todas as onze fontes do modelo colonial permanecem intactas.
As cinco fontes de imigração acrescentadas reutilizam as populações-base
dos modelos brasileiros, com um teto amostral de floor(27/4) = 6 por **grupo**
(não para o conjunto de imigrantes nem para os percentuais estimados).

| Grupo | Referências | n |
|---|---|---:|
| Península Itálica & Mediterrâneo | Lombardia 3, Campânia 3 | 6 |
| Alemanha & Europa Central | Alemães 4, Tchecos 2 | 6 |
| Povos Eslavos & Polacos | Poloneses 1, Ucranianos de Lviv 3 | 4 |
| França | Bretanha francesa | 6 |
| Judeu Ashkenazi | Subamostra controlada | 4 |

Os cinco grupos somam 26 referências; o cálculo não força uma proporção
de ancestralidade. O balanceamento de n é um recorte de sensibilidade,
não evidência de maior acurácia. A França reutiliza a população francesa
do preset brasileiro Outlier. Alemanha conserva o complemento opcional
da referência externa, para não restringir a cobertura obrigatória.

Campânia e Bretanha recebem subamostras por hash fixo, verificadas contra
o BED e as contagens parentais. Reproduzir com
`python scripts/import_cone_sul.py /caminho/ho_merged_plink --immigrants`.
A extensão separada `referencias/cone_sul_immigrants.json` preserva
o hash da extensão colonial. Os demais recortes já existiam no catálogo.

O modelo mantém as referências indígenas antigas e o filtro de transversões
da versão colonial; portanto “moderno” descreve a inclusão de fontes de
imigração modernas, não a idade de todas as referências. As estimativas
continuam exploratórias e dependentes do conjunto de SNPs e das fontes.
O índice de similaridade italiano usa apenas Lombardia e Campânia neste
preset. O limite visual de três candidatas por componente permanece.

### v1.37.0 — Regiões / Países e Golfo da Guiné

O seletor Regiões / Países aparece acima de Modelo pronto.
Brasil reúne os seis modelos existentes; Cone Sul reúne os dois modelos
colonial e moderno. O restante dos respectivos painéis não mudou. O limite
de seis referências por grupo imigrante do moderno permanece, e os índices
de semelhança exibem no máximo três populações por fonte.

Golfo da Guiné passa de 29 para 34 indivíduos nos modelos Brasil (Yoruba 21,
Esan 8, Igbo 2 e Mende 3) e de 8 para 13 no Cone Sul (Yoruba 5, Esan 3,
Igbo 2 e Mende 3). Mende.HO (1) e Mende.DG (2) têm IDs distintos; as contagens
de Mende.DG foram extraídas do BED AADR v66 original, com verificação do hash
do painel, do BED e alinhamento dos marcadores. O índice reúne as duas
coortes Mende em um único candidato. Acrescentar referências pode alterar
as estimativas; a expansão não foi validada como aumento de precisão.

Reprodução: `python scripts/import_gulf_guinea.py /caminho/ho_merged_plink`.
Gana, Togo e Benim continuam pendentes de genótipos autossômicos compatíveis,
com documentação, acesso autorizado e indivíduos distintos. O painel
H3Africa e o estudo genômico do Benim (DOI 10.23708/KDRQMQ) são pistas de
aquisição, não referências incorporadas neste pacote.

### v1.38.0 — Cone Sul: imigração revisada e similaridade regional espanhola

O Modelo Moderno não inclui mais França como fonte padrão. Alemanha & Europa
Central passa de seis para cinco referências: quatro alemãs já existentes e
uma tcheca extraída da subamostra fixa anterior de dois indivíduos, com os
hashes, a cobertura e as contagens das duas populações de origem verificados.
A referência tcheca mantém a cobertura obrigatória; as alemãs continuam
complementares por causa da menor interseção de SNPs. Uma subamostra com uma
pessoa não recebe classificação individual de similaridade. Reduzir n não
impõe limites às proporções nem garante uma redução numérica no resultado.
França continua no catálogo para modelos personalizados e no preset Outlier
Brasileiros, que não sofreu alteração. Os demais presets e o painel base
continuam intactos.

O índice de semelhança peninsular dos dois modelos Cone Sul compara onze
coortes regionais observadas em vez do rótulo genérico Espanha: Andaluzia,
Aragão, País Basco, Galícia, Extremadura, Castela e Leão, Castela-La Mancha,
Catalunha, Valência, Múrcia e Cantábria. No relatório aparecem no máximo as
três primeiras referências classificadas, e o JSON de auditoria conserva
todas. O ranking usa apenas os SNPs comuns com suporte suficiente, sem
reajustar o HMM ou inserir as onze coortes no ajuste de ancestralidade.
O ajuste peninsular permanece com 18 referências e o insular com nove.
Reprodução da subamostra: `python scripts/import_cone_sul_czech.py /caminho/ho_merged_plink`.

### v1.39.0 — Cone Sul moderno: Alemanha & Europa Central supercontrolado

Por escolha do usuário, a fonte Alemanha & Europa Central foi reduzida para
quatro alemães (German_Controlled4_GSE73996); a referência tcheca foi retirada
dos padrões do Cone Sul. A coorte alemã é a mesma subamostra observada de
quatro indivíduos do GSE73996. Não foi possível reduzir a própria coorte sem
os genótipos individuais originais; nenhuma contagem foi fabricada. A fonte
alemã passa a determinar sua própria cobertura, pois não resta coorte
complementar nessa fonte. Isso reduz substancialmente os SNPs em comum:
no painel de referência, 885 loci transversão passam o filtro padrão de
80% de cobertura de todas as fontes e mapa genético positivo, contra 2.402
na versão 1.38.0. A cobertura do RAW real pode reduzir ainda mais esse
total; os resultados são exploratórios e não comparáveis diretamente entre
diferentes conjuntos de marcadores. Os demais componentes e modelos
continuam iguais. As referências tchecas permanecem no catálogo para
configurações personalizadas e modelos brasileiros existentes.
