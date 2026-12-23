# Referências de haplogrupos

Os arquivos contêm somente referências públicas agregadas, sem genótipos de usuários. A leitura do RAW e a classificação acontecem no processo do aplicativo; nenhuma amostra é enviada aos serviços de HaploGrep, Yleaf ou terceiros. Não há download em tempo de execução e não é necessário Java.

## Materno

`mt.json.gz`: projeção de SNPs da árvore **PhyloTree 17-FU1**, incluída no pacote oficial **HaploGrep 2.4.0**. Cada nó preserva nome, pai e mudanças de base em relação ao caminho enraizado na rCRS. Indels e posições de homoplasia são excluídos do suporte. A referência rCRS tem 16.569 bases.

- Pacote: https://github.com/seppinho/haplogrep-cmd/releases/tag/v2.4.0
- Árvore original: `phylotree17_FU1.xml` no JAR dessa versão; o SHA-256 está no JSON.
- rCRS: https://github.com/seppinho/haplogrep-cmd/blob/master/test-data/fasta/rCRS.fasta
- Documentação de posições cobertas em microarrays: https://github.com/seppinho/haplogrep-cmd#genotyping-arrays
- Créditos: Sebastian Schoenherr, Hansi Weissensteiner, Lukas Forer e colaboradores; van Oven/PhyloTree; Dür et al. (2021). Licença do material distribuído pelo HaploGrep: `LICENSE-HaploGrep.txt`.

O classificador Python próprio **não executa HaploGrep**. Usa distância de SNPs
observados entre os 6.401 perfis, mantendo as bases em relação à rCRS. Os caminhos
para ancestral comum são reorientados em **mt-MRCA**, sem alterar os perfis ou
coordenadas: rCRS/H2a2a1 é referência de sequência, não a raiz biológica. A
[documentação original](https://phylotree.org/rCRS-oriented_version.htm) distingue
essa orientação das mutações da direção evolutiva.

Com **20–49 posições informativas**, permite somente grupos amplos convencionais,
com pelo menos três posições independentes observadas sustentando o caminho.
Com **50 ou mais**, permite o ramo comum sustentado dos candidatos empatados,
com pelo menos duas posições independentes no caminho. Isso não garante resolução
de todo subclado. O suporte inclui estados evolutivamente derivados realmente
medidos, inclusive quando a base corresponde à rCRS. Não preenche bases ausentes.
A chamada exige distância mínima não superior a 20% do maior entre o número de
variantes observadas contra rCRS e o suporte medido do caminho. São heurísticas
próprias sem calibração de probabilidade ou validação clínica.

O JSON guarda o alcance (`broad_only` ou `observed_branch`), referência de
coordenadas, raiz ancestral, candidatos e distância mínima aos perfis de melhor
ajuste. Posições discordantes são aquelas incompatíveis com **todos** os perfis
empatados; variantes compatíveis com descendentes não são declaradas erros
apenas por a apresentação retornar um ancestral mais amplo. Empates entre
linhagens sem ancestral útil ficam inconclusivos.

## Paterno — YFull adicional

`yfull.json.gz` é uma projeção independente da árvore **YFull v14** distribuída no
pacote público Yleaf, snapshot `063f17e5882a9b85179bac8c229153f57cb51a8f`:

- Árvore: `yleaf/data/hg_prediction_tables/tree.json`.
- Coordenadas/alelos: `yleaf/data/hg19/new_positions.txt`.
- **42.041 nós**, **243.553 registros de SNPs** bialélicos na região MSY b37.
- Após excluir posições com pares de alelos ou ramos recorrentes incompatíveis,
  **173.680 posições independentes** ficam utilizáveis. Registros com aliases
  da mesma posição não contam como evidências independentes.
- Fontes e SHA-256 estão no arquivo e no manifesto. Créditos: YFull e os autores
  de Yleaf/Erasmus MC; licença distribuída pelo pacote Yleaf em `LICENSE-Yleaf.txt`.

O script `scripts/extend_yfull_references.py` reproduz o arquivo a partir das duas
fontes públicas fixadas, verifica hashes, árvore conectada e pai único, e filtra
região e alelos. Não recebe genótipos pessoais. As referências ISOGG e materna
anteriores permanecem intactas. O aplicativo faz classificação própria e
**não executa Yleaf nem usa seus escores de qualidade**.

YFull e ISOGG são classificados separadamente com os mesmos requisitos de
suporte paterno descritos abaixo. YFull é preferido quando sustenta um ramo;
ISOGG permanece no JSON e na área de detalhes do aplicativo e serve como retorno
quando YFull não estiver disponível ou não resolver. Nomenclaturas não são
mescladas. Grupos maiores divergentes ou duas posições independentes de suporte direto ao nó chamado
mapeadas em ramos incompatíveis entre as árvores deixam o resultado inconclusivo.
Um acordo de letra inicial não confirma equivalência entre subclados.

A existência de um nó na referência não significa que todo RAW contenha SNPs
suficientes para identificá-lo. O algoritmo não infere alelos de referência pela
ausência de variante em arquivo esparso.

## Paterno — ISOGG de comparação

`y.json.gz`: árvore e SNPs ISOGG do **Yleaf**, snapshot `063f17e5882a9b85179bac8c229153f57cb51a8f`.

- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg19/isogg_positions_hg19.txt
- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg_prediction_tables/isogg_tree.json
- Créditos: Diego Montiel Gonzalez, Bram van Wersch e colaboradores, Genetic Identification group/Erasmus MC; ISOGG. Licença do material distribuído pelo Yleaf: `LICENSE-Yleaf.txt` (GPL-3.0).

São mantidos SNPs A/C/G/T bialélicos na região não pseudoautossômica do Y em hg19. Sítios recorrentes de ramos incompatíveis são excluídos. O classificador próprio **não executa Yleaf**. Exige ao menos dez posições informativas e dois SNPs derivados independentes com colocação estável no ramo chamado. Compara caminhos observados, exige pelo menos 80% de concordância em cada ramo com duas ou mais posições medidas e no ramo chamado. Tolera no máximo uma posição ancestral isolada em ancestral acima do nó chamado, preservando-a no JSON; duas negativas no mesmo ancestral ou negativas isoladas em dois sítios ancestrais vetam o caminho. As discordâncias ancestrais totais não podem ultrapassar 10% da união entre suporte derivado e discordâncias no caminho, e no máximo 10% dos positivos podem ficar fora dele. Seleciona o menor total de discordâncias; empates retornam o ancestral comum, desde que ele também tenha suporte direto. Ramos rivais com múltiplos positivos e pelo menos 80% de concordância impedem a chamada; positivos isolados ou ramos rivais majoritariamente ancestrais não vetam toda a linhagem. Esses limites também são heurísticos, não probabilidades.

O suplemento `approximate_major_markers` preserva marcadores da mesma fonte cujo subclado termina em `~` (colocação aproximada no ISOGG). Eles são projetados **somente** para grupos amplos convencionais B–T, nunca para o subclado escrito antes do `~`. Exigem pelo menos três posições derivadas independentes para sustentar um grupo amplo. Uma chamada ancestral num subclado aproximado não exclui o grupo amplo. A exclusão de recorrências considera conjuntamente a tabela estável e esse suplemento, inclusive quando um sítio aparece em grupos incompatíveis. Trata-se de uma regra própria do aplicativo: o Yleaf original exclui os marcadores `~` de seus escores, e a estimativa ampla deve ser interpretada como exploratória. Não há inferência de subclados por ausência de leitura. A nomenclatura corresponde a esse snapshot e não necessariamente à árvore comercial mais recente.

O suplemento é reproduzível com `python scripts/extend_y_major_references.py /caminho/isogg_positions_hg19.txt`. O script verifica o SHA-256 da fonte pública fixada e atualiza o checksum do pacote; não recebe RAWs individuais. Os testes usam perfis públicos ou referências sintéticas, sem genótipos de usuários.

## Limites comuns

Só são aceitas chamadas haploides ou homozigotas em orientação positiva. A análise materna usa coordenadas rCRS em GRCh37 e GRCh38. A paterna aceita GRCh37 e, pelo mapeamento explícito abaixo, GRCh38. Não há tentativa de adivinhar strand, preencher posições ausentes, inferir sexo ou usar percentuais autossômicos como prior. Duplicatas conflitantes, heterozigotos e indels não sustentam a estimativa. O JSON do resultado guarda status, cobertura, método, referências e suporte; o cabeçalho mostra apenas o ramo estimado ou o motivo de indisponibilidade. O modo de demonstração não apresenta linhagens pessoais.


## Limites explícitos de resolução (v1.20)

Um único SNP negativo em um ancestral com apenas essa posição medida não veta
automaticamente uma linhagem sustentada por múltiplos SNPs derivados abaixo
dele. A exceção vale para **uma posição independente em todo o caminho**, nunca
para o próprio nó chamado. Permanecem o mínimo de dois SNPs estáveis no nó
chamado (ou três aproximados apenas para o grupo amplo ISOGG), a concordância de
80% nos ramos medidos com múltiplos SNPs, o limite global de 10% de discordâncias
ancestrais e a rejeição de linhagens rivais sustentadas. Não há exceção específica
para uma família ou amostra. O JSON registra os negativos isolados tolerados.

Descendentes que tenham somente uma posição estável positiva são registrados
como `partial_subclades`, com estado `not_resolved`. Não substituem a chamada
principal e aliases do mesmo SNP não viram evidências independentes. A interface
mostra esses sinais separadamente. Para empates maternos, o JSON e a interface
listam posições SNP não medidas que distinguem os perfis candidatos, sem lhes
atribuir um alelo. O ramo comum permanece como resultado até que dados observados
resolvam o empate. Nenhuma regra foi parametrizada com base em um resultado
pessoal esperado; os testes de regressão usam referências públicas e casos
sintéticos de discordância em ancestrais.

## Leitura paterna GRCh38 (v1.27.0)

`y38.json.gz` contém 198.158 pares unívocos hg38/hg19 extraídos dos arquivos
`yleaf/data/hg38/new_positions.txt` e `isogg_positions_hg38.txt` do mesmo
[commit Yleaf](https://github.com/genid/Yleaf/tree/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg38).

Reprodução: `python scripts/extend_y38_coordinates.py /pasta/com/as/tabelas/hg38`.
O script verifica SHA-256 e só associa registros com nome, colocação no ramo e
alelos ancestral/derivado idênticos. As colocações ISOGG aproximadas mantêm a
projeção ampla B–T. Exige posição única em ambas as direções, sem complementação
de alelos, offsets ou preenchimento de posições ausentes. A classificação
continua excluindo recorrências incompatíveis e usando as duas árvores separadas.

A leitura aceita um build 38 selecionado ou declarado no cabeçalho. Se o usuário
selecionar 38 e o arquivo declarar 37, ou houver duas declarações contraditórias,
a leitura é rejeitada. Um RAW sem cabeçalho depende do build escolhido pelo usuário.
A função retorna QC antes e depois do mapeamento; a árvore e os limiares não
mudaram. Isso amplia a compatibilidade de entrada, não o número de nós YFull.
O modo independente da interface permite essa leitura sem executar o painel
autossômico GRCh37. Na versão 1.27.0 a leitura materna em build 38 ainda estava indisponível. A versão 1.40.0 acrescenta essa leitura quando as coordenadas são rCRS.

## Revisão 1.40.0

### Entrada e cobertura

- O analisador de linhagens aceita tabelas RAW com colunas usuais de
  genótipo ou par de alelos, incluindo cabeçalhos com ordem diferente,
  vírgula, tabulação, ponto e vírgula ou espaços. A orientação é positiva.
- No modo independente, aceita também VCF de uma única amostra, VCF.GZ
  e um único VCF sem compressão interna em ZIP. O limite continua em
  40 MB antes e depois da descompactação. Para arquivos maiores, exporte
  apenas os registros Y e MT de uma pessoa.
- No VCF apenas o GT explícito haploide ou homozigoto conta. Um GT 0
  explicitamente chamado fornece REF. Ausências, indels, blocos END,
  genótipos não resolvidos e sítios reprovados por FILTER ou FT são
  descartados. Um ponto no campo FILTER significa filtro não aplicado.
  O leitor admite PASS ou ponto e, quando DP e GQ estão informados,
  exige DP ≥ 5 e GQ ≥ 20. Esses limites são heurísticos. Heterozigose e
  duplicatas discordantes bloqueiam a posição. Não há inferência de
  heteroplasmia. Um VCF de variantes apenas pode ser insuficiente.
- O DNA mitocondrial exige rCRS (NC_012920.1), com 16.569 posições.
  GRCh38 é aceito e a leitura de chrM legado explicitamente declarado hg19
  é bloqueada. O hg19 original usa uma referência antiga. Veja as
  [notas do UCSC](https://genome.ucsc.edu/FAQ/FAQgenes.html).
  Divergência de REF mitocondrial em SNPs VCF válidos bloqueia a chamada
  materna. Um RAW sem referência declarada depende da versão selecionada
  e da compatibilidade das coordenadas. Falha da referência de Y não
  descarta a leitura de MT e vice-versa.
- Em GRCh38, posições do Y são limitadas a 2.781.480–56.887.902 antes do
  mapeamento. Veja os [limites PAR do GRC](https://www.ncbi.nlm.nih.gov/grc/human).
  GRCh37 e a conversão de SNPs da referência anterior foram preservados.

### Escolha do ramo

No Y, marcadores derivados isolados em uma única cadeia de descendentes
sem negativos nessa cadeia deixam de invalidar um ancestral diretamente
sustentado. Cada descendente precisa ter apenas um SNP estável positivo.
Esses sinais ficam separados do suporte do ancestral e não bastam para
promover o subclado. Bifurcações incompatíveis continuam sujeitas às regras
de conflito. A escolha mais específica entre árvores exige, quando uma
árvore parou no tronco compartilhado, ao menos dois SNPs estáveis do tronco
na mesma posição filogenética nas duas árvores, dois SNPs distintos no
ramo mais específico e ausência de conflito entre as colocações observadas.
O JSON registra a política usada. Duas árvores podem compartilhar dados e
não representam replicação em amostras independentes.

Em MT, havendo discordância mínima diferente de zero ou menos de 100
posições informativas, o classificador inclui na análise de sensibilidade
os perfis a uma diferença do melhor ajuste. Quando o ramo muda, retorna o
ancestral comum com suporte ou indica resultado inconclusivo. A regra é
heurística e pode reduzir a resolução. Permanecem os pisos de 20 e 50
posições, a restrição de grupos amplos e os limites de discordância.
O JSON distingue o melhor ajuste, o ramo informado, os marcadores usados,
os concorrentes a uma diferença e os dados ausentes.

### Comparação interna de versões

Mesma seleção de 7.166 indivíduos com anotação ISOGG elegível no AADR v66
HO, genótipos em pelo menos dez sítios selecionados do Y e um registro por
indivíduo. O script cruza os identificadores do painel e dos metadados,
retém a maior cobertura entre duplicatas e compara apenas a letra do
grupo principal nos casos definidos pelo protocolo. Há 175 posições
compatíveis no subconjunto fornecido. As contagens incluem os resultados
sem resolução no denominador da cobertura.

| Resultado | v1.39.0 | v1.40.0 |
|---|---:|---:|
| Grupo principal igual à anotação | 3.250 | 3.919 |
| Grupo principal diferente | 11 | 13 |
| Tronco amplo ou outro rótulo fora da comparação | 547 | 1.767 |
| Sem classificação | 3.358 | 1.467 |
| Grupos comparáveis / 7.166 | 45,51% | 54,87% |
| Concordância entre os comparáveis | 99,66% | 99,67% |

O número absoluto de divergências cresceu em dois. A diferença de
concordância é pequena e não comprova ganho de precisão geral. Os dados
foram usados durante o desenvolvimento, e podem compartilhar informações
com as árvores. Esse é um teste de consistência interna com rótulos amplos.
Não é validação independente de subclado nem previsão de desempenho por
empresa de genotipagem.

No ensaio sintético, 12 perfis MT de referência recuperaram o rótulo
esperado em cada build. Em 16 casos construídos com dois erros, um deles
imitando um descendente, o novo algoritmo recuperou o ramo de origem
nos 16. Esses casos foram desenhados especificamente para exercitar a
regra de sensibilidade. Em 12 perfis Y com apenas um sinal no descendente
o resultado ficou no ancestral sustentado. Acrescentar o segundo marcador
do descendente recuperou os 12 ramos simulados. As simulações reutilizam
as árvores da aplicação.

Para reproduzir, execute os comandos na raiz do projeto usando os arquivos
públicos originais em uma pasta externa. O primeiro teste usa somente os
dados incorporados ao app. O segundo valida os hashes dos arquivos públicos.
Os scripts emitem apenas contagens agregadas. Para a linha de base, use
os mesmos scripts com o módulo de classificação da versão 1.39.0.

```bash
python scripts/audit_lineages.py
python scripts/audit_y_panel.py /caminho/ho_merged_plink /caminho/AADR_v66_p1_HO.janno.txt
```
