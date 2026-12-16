# Referências de haplogrupos

Os dois arquivos contêm somente referências públicas agregadas, sem genótipos de usuários. A leitura do RAW e a classificação acontecem no processo do aplicativo; nenhuma amostra é enviada aos serviços de HaploGrep, Yleaf ou terceiros. Não há download em tempo de execução e não é necessário Java.

## Materno

`mt.json.gz`: projeção de SNPs da árvore **PhyloTree 17-FU1**, incluída no pacote oficial **HaploGrep 2.4.0**. Cada nó preserva nome, pai e mudanças de base em relação ao caminho enraizado na rCRS. Indels e posições de homoplasia são excluídos do suporte. A referência rCRS tem 16.569 bases.

- Pacote: https://github.com/seppinho/haplogrep-cmd/releases/tag/v2.4.0
- Árvore original: `phylotree17_FU1.xml` no JAR dessa versão; o SHA-256 está no JSON.
- rCRS: https://github.com/seppinho/haplogrep-cmd/blob/master/test-data/fasta/rCRS.fasta
- Documentação de posições cobertas em microarrays: https://github.com/seppinho/haplogrep-cmd#genotyping-arrays
- Créditos: Sebastian Schoenherr, Hansi Weissensteiner, Lukas Forer e colaboradores; van Oven/PhyloTree; Dür et al. (2021). Licença do material distribuído pelo HaploGrep: `LICENSE-HaploGrep.txt`.

O classificador Python próprio **não executa HaploGrep**. Usa distância de SNPs observados e retorna o ramo comum aos candidatos empatados. Exige pelo menos 50 posições informativas, duas variantes sustentando o ramo e, no máximo, uma discordância que não exceda 20% das variantes observadas. Esses filtros são heurísticas conservadoras, sem calibração de probabilidade ou validação clínica. O resultado é exploratório e pode ser inconclusivo. A existência de 100% de compatibilidade em posições medidas não significa certeza de um subclado.

## Paterno

`y.json.gz`: árvore e SNPs ISOGG do **Yleaf**, snapshot `063f17e5882a9b85179bac8c229153f57cb51a8f`.

- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg19/isogg_positions_hg19.txt
- https://github.com/genid/Yleaf/blob/063f17e5882a9b85179bac8c229153f57cb51a8f/yleaf/data/hg_prediction_tables/isogg_tree.json
- Créditos: Diego Montiel Gonzalez, Bram van Wersch e colaboradores, Genetic Identification group/Erasmus MC; ISOGG. Licença do material distribuído pelo Yleaf: `LICENSE-Yleaf.txt` (GPL-3.0).

São mantidos SNPs A/C/G/T bialélicos na região não pseudoautossômica do Y em hg19. Sítios recorrentes de ramos incompatíveis são excluídos. O classificador próprio **não executa Yleaf**. Exige ao menos dez posições informativas, dois SNPs derivados independentes no ramo chamado e compatibilidade do caminho ancestral medido. Evidência incompatível torna o resultado inconclusivo. A nomenclatura corresponde a esse snapshot e não necessariamente à árvore comercial mais recente.

## Limites comuns

Só são aceitas chamadas haploides ou homozigotas em orientação positiva, em GRCh37. Não há tentativa de adivinhar strand, preencher posições ausentes, inferir sexo ou usar percentuais autossômicos como prior. Duplicatas conflitantes, heterozigotos e indels não sustentam a estimativa. O JSON do resultado guarda status, cobertura, método, referências e suporte; o cabeçalho mostra apenas o ramo estimado ou o motivo de indisponibilidade. O modo de demonstração não apresenta linhagens pessoais.
