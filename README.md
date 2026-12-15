# Autossomal RAWDATA · Ancestralidade Aberta

Aplicativo Streamlit para análise exploratória de RAW autossômico, com referências incluídas e relatório em fundo branco, faixas coloridas por ancestralidade e percentuais à direita.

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
3. Escolha um modelo pronto e clique em **Carregar modelo**. Expanda as fontes para editar suas populações.
4. Opcionalmente, use **Escolher uma população conhecida** para substituir uma fonte ou adicionar outra.
5. Clique em **Analisar DNA**. Baixe a imagem PNG, o relatório HTML ou o ZIP completo.

O modelo pode ser exportado/importado em JSON, incluindo as fontes e os parâmetros. Uma mesma população não pode ser usada em duas fontes. Adicionar/substituir uma população conhecida transfere essa referência entre as fontes, sem fixar percentuais. Fontes removidas redistribuem seus pesos entre as que permanecerem.

## Painel e modelos incluídos

- **144 populações**, provenientes de **1.736 indivíduos** selecionados do subconjunto PLINK HO fornecido para o projeto.
- **28.228 marcadores autossômicos antes dos filtros**. O total aproveitado depende do RAW e das fontes escolhidas. Não é o AADR completo.
- Contagens alélicas e quantidades de genótipos presentes por população, sem IDs amostrais. Os grupos pequenos mantêm seus tamanhos reais.
- Catálogo completo em `referencias/populacoes.csv`; metadados e hashes em `referencias/manifesto.json`.

| Modelo pronto | Composição das fontes |
|---|---|
| Brasil — detalhado (análise anterior) | 10 fontes, com os agrupamentos da análise que originou o projeto |
| Brasil — três fontes amplas | Ibérico, subsaariano e indígena brasileiro |
| Brasil — Galician + Andalusian | Modelo detalhado com a fonte ibérica restrita à Galícia e Andaluzia |
| Brasil — indígena apenas Suruí | Modelo detalhado com a fonte indígena limitada a Suruí |
| Global — exploratório | Fontes europeias, africanas, americanas, asiáticas e oceânicas amplas |

Não há portugueses modernos, Açores, Madeira, Romani ou amostragem regional adequada de Angola/Congo neste catálogo. As referências bantas disponíveis são aproximações do Malawi, da África austral e oriental. Os modelos não usam Canárias. Os nomes e tamanhos de todas as populações aparecem na interface.

**Sefardita e MENA são fontes separadas.** Um valor MENA não é renomeado como sefardita. Suruí/Karitiana não identificam o povo ancestral da pessoa. Escolher uma fonte correspondente a uma origem familiar não comprova etnia, religião, país ou origem genealógica.

## Formatos aceitos

- Ancestry: `rsid chromosome position allele1 allele2`.
- 23andMe: `rsid chromosome position genotype`.
- MyHeritage: `RSID,CHROMOSOME,POSITION,RESULT`.
- RAW unificado com dois pares de alelos por linha; discordâncias são excluídas.
- TXT, CSV ou TSV, com opção de GZ/ZIP. O ZIP deve conter exatamente um RAW textual.

Limite de 40 MB tanto para o arquivo enviado quanto para o RAW descompactado. Apenas autossomos 1–22, rsIDs e posições compatíveis e alelos A/C/G/T. Não aceita G25, K36, VCF ou relatórios de percentuais. O painel usa build 37 conforme os metadados herdados; a implementação não faz liftover nem auditoria independente do build. Um RAW que declare build 38 é rejeitado.

## Cálculo e limites

O núcleo Python soma as contagens de A1 das populações de cada fonte e estima frequências com meia contagem adicional por alelo. Harmoniza por rsID, cromossomo, posição e fita; descarta chamadas conflitantes e SNPs A/T ou C/G ambíguos. Só as chamadas presentes no painel são retidas em memória durante a harmonização.

Por padrão, exige 80% de cobertura em cada fonte e espaçamento mínimo de 0,02 cM. Um HMM diploide não faseado ajusta as fontes por máxima verossimilhança, com reinício por cromossomo e retenção `exp(-8 × distância_em_Morgans)`. Dois pontos iniciais são testados; nenhuma proporção pessoal é fixada. O limite inferior numérico dos pesos é `1e-8`. A transição não data a mistura.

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
python executar.py meu_raw.txt --nome "Minha análise" --modelo "Brasil — três fontes amplas"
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
