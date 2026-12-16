# Referências de haplogrupos

Os dois arquivos contêm somente referências públicas agregadas, sem genótipos de usuários. A leitura do RAW e a classificação acontecem no processo do aplicativo; nenhuma amostra é enviada aos serviços de HaploGrep, Yleaf ou terceiros. Não há download em tempo de execução e não é necessário Java.

## Materno

`mt.json.gz`: projeção de SNPs da árvore **PhyloTree 17-FU1**, incluída no pacote oficial **HaploGrep 2.4.0**. Cada nó preserva nome, pai e mudanças de base em relação ao caminho enraizado na rCRS. Indels e posições de homoplasia são excluídos do suporte. A referência rCRS tem 16.569 bases.

- Pacote: https://github.com/seppinho/haplogrep-cmd/releases/tag/v2.4.0
- Árvore original: `phylotree17_FU1.xml` no JAR dessa versão; o SHA-256 está no JSON.
- rCRS: https://github.com/seppinho/haplogrep-cmd/blob/master/test-data/fasta/rCRS.fasta
- Documentação de posições cobertas em microarrays: https://github.com/seppinho/haplogrep-cmd#genotyping-arrays
- Créditos: Sebastian Schoenherr, Hansi Weissensteiner, Lukas Forer e colaboradores; van Oven/PhyloTree; Dür et al. (2021). Licença do material distribuído pelo HaploGrep: `LICENSE-HaploGrep.txt`.

O classificador Python próprio **não executa HaploGrep**. Usa distância de SNPs observados e retorna o ramo comum aos candidatos empatados. Exige pelo menos 50 posições informativas, duas variantes sustentando o ramo e discordâncias que não excedam 20% das variantes observadas. Não há veto absoluto por haver mais de uma discordância: erros ou variantes privadas não devem descartar automaticamente um ramo sustentado. O JSON registra contagem e posições discordantes. Esses filtros são heurísticas exploratórias, sem calibração de probabilidade ou validação clínica. A existência de 100% de compatibilidade em posições medidas não significa certeza de um subclado.

## Paterno

`y.json.gz`: árvore e SNPs ISOGG do **Yleaf**, snapshot `063f17e5882a9b85179bac8c229153f57cb51a8f`.

- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg19/isogg_positions_hg19.txt
- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg_prediction_tables/isogg_tree.json
- Créditos: Diego Montiel Gonzalez, Bram van Wersch e colaboradores, Genetic Identification group/Erasmus MC; ISOGG. Licença do material distribuído pelo Yleaf: `LICENSE-Yleaf.txt` (GPL-3.0).

São mantidos SNPs A/C/G/T bialélicos na região não pseudoautossômica do Y em hg19. Sítios recorrentes de ramos incompatíveis são excluídos. O classificador próprio **não executa Yleaf**. Exige ao menos dez posições informativas e dois SNPs derivados independentes com colocação estável no ramo chamado. Compara caminhos observados, exige pelo menos 80% de concordância em cada ramo medido do caminho e no máximo 10% dos positivos fora dele. Seleciona o menor total de discordâncias; empates retornam o ancestral comum, desde que ele também tenha suporte direto. Ramos rivais com múltiplos positivos e pelo menos 80% de concordância impedem a chamada; positivos isolados ou ramos rivais majoritariamente ancestrais não vetam toda a linhagem. Esses limites também são heurísticos, não probabilidades.

O suplemento `approximate_major_markers` preserva marcadores da mesma fonte cujo subclado termina em `~` (colocação aproximada no ISOGG). Eles são projetados **somente** para grupos amplos convencionais B–T, nunca para o subclado escrito antes do `~`. Exigem pelo menos três posições derivadas independentes para sustentar um grupo amplo. Uma chamada ancestral num subclado aproximado não exclui o grupo amplo. A exclusão de recorrências considera conjuntamente a tabela estável e esse suplemento, inclusive quando um sítio aparece em grupos incompatíveis. Trata-se de uma regra própria do aplicativo: o Yleaf original exclui os marcadores `~` de seus escores, e a estimativa ampla deve ser interpretada como exploratória. Não há inferência de subclados por ausência de leitura. A nomenclatura corresponde a esse snapshot e não necessariamente à árvore comercial mais recente.

O suplemento é reproduzível com `python scripts/extend_y_major_references.py /caminho/isogg_positions_hg19.txt`. O script verifica o SHA-256 da fonte pública fixada e atualiza o checksum do pacote; não recebe RAWs individuais. Os testes usam perfis públicos ou referências sintéticas, sem genótipos de usuários.

## Limites comuns

Só são aceitas chamadas haploides ou homozigotas em orientação positiva, em GRCh37. Não há tentativa de adivinhar strand, preencher posições ausentes, inferir sexo ou usar percentuais autossômicos como prior. Duplicatas conflitantes, heterozigotos e indels não sustentam a estimativa. O JSON do resultado guarda status, cobertura, método, referências e suporte; o cabeçalho mostra apenas o ramo estimado ou o motivo de indisponibilidade. O modo de demonstração não apresenta linhagens pessoais.
