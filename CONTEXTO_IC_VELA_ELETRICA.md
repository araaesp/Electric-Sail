# Passagem de contexto — IC de vela elétrica

Atualizado em **27/11/2026**. Projeto de iniciação científica de Alejandro Reyes Alves de Abreu (UFMG), em colaboração com Lucas Gouvêa Meireles (UNESP), Maria Cecilia Pereira, Pedro Palma Maia Ornelas e João Gabriel Nicácio de Jesus (UFMG). Lucas tem orientado as comparações físicas. A professora que acompanhou a apresentação do código pediu mais clareza e consistência, mantendo a lógica.

O outro chat terá acesso às mesmas pastas. Leia o repositório recursivamente, incluindo os notebooks anteriores e o TCC, sempre que uma questão exigir a implementação ou a derivação original. Este documento registra as decisões, interpretações, resultados e perguntas que o código sozinho não comunica.

## Estado atual e prioridade

- Repositório em **C:/Users/abreu/UFMG/IC-MC/n-body-simulator**, branch main. Em 27/11, HEAD era 24cab80, com alterações locais no notebook principal. Consulte o arquivo da cópia de trabalho e preserve essas alterações.
- Notebook principal: [src/analise_perfil_real_direto_invertido.ipynb](src/analise_perfil_real_direto_invertido.ipynb). Tem **24 células** na contagem humana. As **21–24** são o foco atual. A última edição retirou a tabela de hipérboles de baixo do gráfico da 24. A figura continua com todos os 28 pares, sete marcados com triângulos.
- Objetivo original: investigar **se existem épocas favoráveis para lançar uma vela elétrica** usando os dados históricos. Os primeiros experimentos de data não estabeleceram uma janela ótima. Os ensaios recentes investigam um mecanismo mais específico: **quando e por que inverter a ordem de duas condições, com cinco anos em cada uma, muda o resultado orbital**.
- **Nos 28 pares, A estava mais perto do Sol no quinto ano e passou a receber a condição de maior empuxo de referência a 1 UA. Mesmo assim, 14 terminaram à frente em energia e 14 terminaram atrás.** O usuário destacou que estar mais perto é esperado para A nesse desenho experimental. Isso ajuda a entender a recuperação, mas não distingue o grupo que ultrapassa.
- A comparação de maior interesse neste momento é **03 × 20**. Mantém o mesmo vento mais forte e muda somente a velocidade do vento na condição mais fraca, obtendo resultados finais de sinais opostos. A seção dos resultados detalha os números. A intenção é ter explicações simples e verificáveis para discutir com Lucas.

## Como retomar o trabalho

- Comece pelas células **1, 2, 5 e 21–24**. Para reproduzir as análises recentes, execute nessa ordem. A 2 define o perfil e o integrador e roda as duas primeiras trajetórias. A 5 define o cálculo da energia e dos elementos orbitais e usa as trajetórias da 2. A execução salva da célula 10 contém um **KeyboardInterrupt** do lote histórico. As saídas das células abaixo dela podem pertencer a uma execução anterior. O lote 8–15 é independente da análise recente.
- No Windows, use **.venv-simulator/Scripts/python.exe** e o kernel correspondente. Esse ambiente já existe e está ignorado pelo Git. Houve um .venv anterior inválido, alerta de intérprete do VS Code e um volume grande de arquivos na lista para commit. Se o alerta voltar, confira o caminho desse ambiente existente. O projeto usa scipy, ipywidgets e seaborn pelo requirements.txt. Muitos imports e caminhos dos notebooks pressupõem **src/** como diretório de execução. A identidade do Git também foi tratada anteriormente.
- Os notebooks salvam tabelas e figuras. As variáveis em memória incluem **switch_runs**, **order_cases**, **order_summary_df**, **recovery_results**, **recovery_table** e **semiaxis_recovery_df**. Após reiniciar o kernel, reexecute as dependências para usá-las. As células 21 e 23 são as etapas caras. O seletor da 23 apenas redesenha a partir dos resultados em memória. A saída salva pode conter apenas a referência ao widget. A tabela geral e as figuras estáticas podem ser lidas diretamente do notebook.
- Preferências do usuário: respostas em português, muito didáticas quando houver dúvida conceitual, exemplos reais em vez de generalidades, código enxuto, nomes curtos e inequívocos, comentários localizados junto às conversões e à física. Preservar a lógica ao organizar código. Explicar a proposta antes de implementar quando o pedido for de entendimento ou plano. Evitar gráficos com todas as linhas sobrepostas e execuções repetidas sem necessidade.

## O modelo e as decisões físicas já tomadas

O simulador gravitacional precede a IC e também suporta outras sondas e vela fotônica. A IC usa **vela elétrica**, com fios positivos que interagem com o vento solar. A infraestrutura é N-body, mas o experimento recente usa **Sol e uma sonda**. O [README](README.md) mapeia os pontos de entrada. Para o fluxo da e-sail, são especialmente relevantes o JSON em resources, o modelo em src/solar_sail, schemas, a classe da sonda, o serviço e o solver. Os notebooks recentes integram seus próprios perfis temporais reutilizando a função de força da vela. O script by_hand e os notebooks históricos são referências, não o fluxo principal desses resultados.

### Configuração de referência

- A sonda começa quase circular a **1 UA**, com posição \([149600000,0,0]\) km e velocidade \([0,29{,}78,0]\) km/s. O JSON tem massa gravitacional da sonda de 100 kg, 100 fios, comprimento de 20 km por fio, 4000 V, raio de fio \(10^{-8}\) km e raio de colisão de 0,01 km.
- A massa gravitacional é usada pelo solver. A aceleração propulsiva usa a massa seca calculada pelo modelo das equações 75–76. A função calcula força por metro em SI e converte a aceleração de volta para km/s². Distinguir velocidade do vento, em km/s, e tensão, em volts.
- O JSON tem atitude zero. As células recentes sobrescrevem com **\(\phi=-30^\circ\)** e **\(\theta=0^\circ\)**. O sinal de \(\phi\) dá componente a favor do movimento na órbita prograda coplanar usada. Os ângulos são lidos em graus e convertidos em radianos. Atitude zero **ainda produz empuxo radial**. O vetor de fatores nesse caso é \([0,0,2]\) e o prefator já contém \(1/2\). Para comparar com órbita gravitacional pura, a aceleração da vela precisa ser explicitamente desligada. Isso respondeu à dúvida sobre a órbita não fechar ao zerar os ângulos em data_analysis.ipynb.
- O integrador de perfis recentes é RK45, com rtol \(10^{-6}\), atol \(10^{-9}\) e limite de passo dado pelo menor entre um dia e a duração dividida por 1000. A energia específica heliocêntrica parte perto de **–443,70 km²/s²** por \(v^2/2-\mu/r\). O solver geral registra aceleração gravitacional separadamente em gravity_log.csv. As células recentes usam a própria rotina de integração.

### Vento solar e percentis

A saída salva da célula 1 cobre **28/11/1963 a 31/08/2026**. O arquivo src/atividade_solar.csv contém ano, dia do ano, hora, temperatura do plasma (K), densidade de prótons (cm⁻³) e velocidade do plasma (km/s). Houve uma dúvida sobre lacunas antes de 1994. A série começa em 1963 e tem amostras antes de 1994. Para quantificar cobertura, conte medidas válidas por variável antes de interpolar.

A célula 1 ordena por data, remove duplicatas, trata valores não finitos ou fora dos intervalos abertos \((0,10^6)\) K, \((0,100)\) cm⁻³ e \((200,1000)\) km/s como inválidos e interpola no tempo. A saída registra 3889 substituições em temperatura, 3325 em densidade e 2602 em velocidade. O código atual usa **EMA_DAYS = 365** apesar de referências a 30 dias em nomes, comentários e títulos. Confira o valor efetivo antes de usar a EMA para definir eventos.

Os percentis recentes são **por coluna, em toda a tabela processada**, sem recorte de 1980 e sem usar a média móvel. P50 é a mediana. As três propriedades de um mesmo cenário podem vir de datas diferentes. Mudar a tensão altera a força calculada, e as medianas de entrada são as mesmas.

| Nível | Densidade (cm⁻³) | Temperatura (K) | Velocidade (km/s) |
|---|---:|---:|---:|
| P10 | 2,7 | 32.250 | 331 |
| P50 | 6,0 | 82.198 | 418 |
| P90 | 12,6 | 211.438,754 | 577 |

O notebook converte densidade para m⁻³ e usa \(T_K/11604{,}5\) para obter a energia equivalente em eV. O extremo de 985.748 K passa pelo filtro e equivale a ~84,95 eV. Manter esse extremo fixo por dez anos faz parte de um teste sintético. A tabela documenta temperatura do plasma, enquanto o código chama o parâmetro de \(T_e\). A convenção foi usar a coluna disponível no modelo. O usuário pediu para deixar a distinção entre temperaturas de elétrons e prótons fora daquela análise.

O serviço padrão seleciona uma linha na data inicial e mantém as referências. O notebook com ProfileWind pode atualizar essas referências ao longo do tempo. Nos cenários sintéticos elas ficam constantes dentro de cada trecho e representam valores a 1 UA. A data padrão **01/01/2000** serve de referência para a duração. O vento sintético não corresponde à série histórica de 2000 a 2010.

### Revisão do TCC e ajustes no código

- O TCC de Pedro Hissa está na raiz. Lucas questionou a origem de Fx, Fy, Fz, a norma maior que 1 e o sistema de coordenadas dos ângulos. A discussão sobre a equação 102 envolveu o referencial do corpo \(O_b\) e o orbital \(O_o\) pela notação do PDF. O código atual trata as três expressões como **fatores de componentes em \(O_o\)** com um prefator de força. A norma pode exceder 1 porque são fatores de força, e a rotação preserva a norma correspondente. Para revisar a derivação original, confronte as equações e a figura da p. 50 do TCC.
- A eclíptica é o plano inercial \(x_i,y_i\). Na base adotada \(z_o\) é radial, \(y_o\) é o produto vetorial normalizado \(\hat z_i\times z_o\), e \(x_o=y_o\times z_o\). As colunas da matriz são os eixos orbitais escritos no inercial. Essa matriz multiplica a força em \(O_o\) para escrevê-la no inercial. A base anterior seguia mais de perto o plano instantâneo de movimento e podia dar outra resposta em órbita inclinada. Os ângulos são de atitude da vela em relação à base usada no modelo. \(\theta\) pode induzir inclinação; a inclinação da órbita é determinada pelo estado. Nos diagnósticos, o tangente é calculado a partir de posição e velocidade relativas ao Sol e pode divergir de \(y_o\) em uma órbita inclinada.
- A correção radial antes aparecia tanto em \(n,T\) dentro do cálculo da força quanto na magnitude da aceleração. Hoje a força por metro é calculada **a 1 UA** e a função de aceleração aplica **uma vez** \((1\ \mathrm{UA}/r)^{7/6}\), conforme a aproximação da eq. 73. O parâmetro radial opcional da função de empuxo foi removido. As projeções de vento local ainda podem mostrar \(n(r)\propto r^{-2}\) e \(T(r)\propto r^{-1/3}\) como diagnóstico.
- Por decisão do usuário, a orientação e a distância usadas na função de força mantêm a aproximação da posição integrada da sonda como posição relativa ao Sol. A energia e as distâncias de diagnóstico usam **sonda menos Sol**. Os testes recentes verificam a consistência da física implementada, incluindo a lei radial e o balanço de energia. Uma comparação integral com o TCC exige ler a derivação e as hipóteses do PDF.
- As componentes do vetor de fatores são \((\cos\phi\sin\theta\cos\theta,\ -\sin\phi\cos\phi\cos^2\theta,\ 1+\cos^2\phi\cos^2\theta)\). Na atitude coplanar usada, o empuxo radial é cerca de quatro vezes o tangencial. Energia depende da projeção da aceleração na velocidade. Empuxo radial para fora faz trabalho negativo se a sonda estiver indo para dentro, nulo se o movimento for instantaneamente transversal e positivo se estiver indo para fora. A atitude fixa prograda, por si só, não prova monotonicidade de energia em todo caso. Houve curvas mais antigas com quedas e curvas posteriores sem a mesma queda. Para atribuir uma diferença a uma correção específica, compare versões e configurações iguais.
- Uma revisão de clareza agrupou constantes e unidades, uniformizou os nomes da massa de elétron e próton, distinguiu tensão de velocidade e incluiu um README curto. O JSON é configuração. Explicações de unidades e do fluxo ficam nos comentários do código ou README, evitando adicionar chaves de comentário ao JSON.

## Caminho das análises até os ensaios atuais

### Senoidal, real invertido e lançamento deslocado

- Data_analysis_2_17-08.ipynb começou com vento senoidal, ciclo de 11 anos, pico de referência em 2020 e comparação de 22 anos. As células 5–9 tratavam diagnóstico das séries, perfil real direto/invertido, comparação numérica, trajetórias e propriedades locais. analise_senoidal_pico_vale.ipynb separou a análise senoidal e incorporou elementos orbitais e diferença de energia. O notebook principal consolidou a linha de dados reais.
- Suas células **1–7** comparam a mesma janela histórica em ordem direta e invertida. No exemplo salvo de 2003-01-10 a 2009-01-10, os dois casos passam por 1,524 UA após cerca de 1155 e 713 dias, respectivamente, e terminam a 2,100 e 1,800 UA. Cruzar antes e terminar mais longe respondem perguntas diferentes.
- As células **8–15** usam duas janelas históricas em ordem cronológica, iniciadas em eventos sucessivos escolhidos, sem inverter a série. Datas atuais **1974-09-01** e **1980-01-01**, configuráveis. Durações padrão **6, 11, 22 e 44 anos**. A marca em **1,524 UA** indica distância heliocêntrica comparável à órbita de Marte, e a simulação prossegue até o fim. A saída salva da 11 dá distâncias finais pico/vale de 2,692/2,865, 4,681/4,327, 12,013/12,345 e 38,824/35,773 UA, respectivamente. O ranking muda com a duração. Distância final, distância máxima e semieixo não são intercambiáveis. O usuário também solicitou distância máxima e evolução de \(\Delta a/\Delta t\). O resumo atual da célula 11 não tem essas colunas. Confira o código antes de tratar esse pedido antigo como concluído.
- A pergunta sobre pico de atividade produzir energia menor que vale levou a separar **pico de uma variável ou da atividade** de **pico de empuxo**. Os máximos de \(n,T,v\) não coincidem necessariamente e a resposta do modelo a \(v\) não é sempre crescente.

### Datas históricas em pares — célula 16

Lucas pediu um gráfico de dispersão de diferença de energia final por data de lançamento, com cores para diferentes defasagens. A ideia inicial usava 1, 2 e 3 anos. A configuração atual usa missões de **6 anos**, defasagens de **12, 6 e 1 ano**, e lançamentos-base **a cada 3 anos**. A data no eixo x é a mais antiga. \(\Delta E=E_\mathrm{antigo}-E_\mathrm{posterior}\). O log lista a união de datas-base e datas posteriores. A sequência 1963, 1964, 1966, 1967 é esperada com essas defasagens. São **45 pares a partir de 34 missões únicas**, 15 pares por intervalo, com diferenças entre cerca de −41 e +65 km²/s². Houve um relato de gráfico cortado na interface e a execução numérica estava disponível.

O lote maior de busca por datas teve discussão de **106 missões** e de várias durações, incluindo 6, 11, 16, 21, 26 e, em versões anteriores, 44 anos. Pelo custo, o usuário reduziu para seis anos e considerou essa abordagem visual pouco promissora. A dispersão histórica não sustentou uma regra simples de data ideal. A ideia de substituir energia por quantidade de movimento foi descartada para focar na decisão de lançamento. Os ensaios controlados seguintes tentam explicar mecanismos para eventualmente voltar à pergunta sobre datas históricas.

### Extremos, tensão e sensibilidade — células 17–20

- **17. Quatro ensaios sintéticos de dez anos.** Pegam mínimos e máximos de \(v,T,n\) separadamente, conforme Lucas confirmou. Os valores não precisam ter ocorrido na mesma data. Referências constantes, correção radial no empuxo, atitude \(-30^\circ,0^\circ\) e 4 kV. Houve recorte a partir de 1980 em uma etapa e depois retirada desse recorte. Extremos salvos: 212–963 km/s, 7705–985748 K e 0,1–60,3 cm⁻³. Nas combinações (máx v,T / máx n), (máx v,T / mín n), (mín v,T / máx n) e (mín v,T / mín n), as energias finais são –443,6734, –443,7045, +190,7677 e –367,5216 km²/s². Azul e laranja parecem uma só linha porque o ganho de ambos os casos de velocidade máxima é muito baixo na escala (0,0312 e 0,000026 km²/s²).
- **18. Empuxo por metro de fio a 1 UA em função da velocidade**, para 2, 4, 6, 8, 10, 12, 16 e 20 kV. Densidade e temperatura fixas nas medianas da tabela. O pico na grade passa de 145 km/s em 2 kV para 462,5 km/s em 20 kV. Em 4 kV está em 207,5 km/s, com 10,805 nN/m. O máximo vai de 5,402 a 54,027 nN/m. Com \(n,T\) fixos, a fórmula agrupa \(v^2/V\); a evolução observada é compatível com \(v_\mathrm{pico}\propto\sqrt V\) e com um máximo de empuxo por metro aproximadamente proporcional a \(V\). Para aceleração ou energia, a massa seca também depende de \(V\).
- **19. Sensibilidade com 75 simulações únicas de dez anos**, em 4 kV. Uma propriedade por vez vai de P10 a P90 em passos de dez percentis, enquanto as outras duas ficam ambas em P10, ambas em P50 ou ambas em P90. São três trios de painéis, nove curvas em cada painel. O cenário-base é reaproveitado nas três varreduras de cada trio.
- **20. Diferença entre P10 e P90 para cada painel**, comparada no tempo. Informa diferença assinada, amplitude máxima, instante do máximo e diferença final. Diferenças finais P90–P10 em km²/s²:

| Outras duas fixas | Varia \(n\) | Varia \(v\) | Varia \(T\) |
|---|---:|---:|---:|
| P10 | +144,60 | −259,49 | +128,39 |
| P50 | +119,53 | −365,09 | +96,29 |
| P90 | +76,06 | −716,59 | +43,64 |

Nesse intervalo e a 4 kV, \(v\) foi a propriedade de maior efeito em módulo nas três bases e passar de P10 a P90 de \(v\) reduziu a energia final. É a sensibilidade dos cenários estudados. A fórmula inclui a velocidade em uma exponencial, e olhar só o expoente no numerador não determina dominância. Para uma comparação matemática em outros regimes, use derivadas de \(\ln F\) em relação a \(\ln n,\ln T,\ln v\) ou perturbações com amplitudes comparáveis.

## O experimento principal — duas metades de cinco anos

Lucas pediu variar propriedades durante a própria missão. O exemplo inicial era alternar densidade P10 e P90 com as outras duas grandezas fixas e repetir na ordem inversa. Generalizamos para **todas as condições P10/P90 de \(n,T,v\)**. A ordem na legenda é sempre **densidade/temperatura/velocidade**, por exemplo, 90/90/10. Um valor alto de percentil não significa necessariamente empuxo alto.

### Célula 21 — construção das simulações

- Oito condições por metade, \(2^3\), e \(8\times8=64\) missões de dez anos. Oito são referências constantes, e 56 têm alguma mudança no quinto ano. As 56 formam **28 pares inversos**, quatro por grupo de propriedades que mudam (\(n\), \(T\), \(v\), \(n,T\), \(n,v\), \(T,v\), \(n,T,v\)).
- Cada par tem duas missões \(C_1\to C_2\) e \(C_2\to C_1\). Cada missão é contínua. A integração em dois trechos evita atravessar a descontinuidade de força dentro de um passo. O segundo trecho começa usando a posição e a velocidade do estado final aceito no primeiro, com checagem explícita de continuidade. O corpo não volta a 1 UA na troca. O resultado é alinhado numa única série.
- Atitude fixa \(-30^\circ,0^\circ\), tensão de 4 kV e parâmetros físicos iguais entre A e B. Oito painéis de energia com oito curvas cada, mesma cor para um par, traços distintos para as ordens, marca no ano 5. O oitavo painel é das oito referências constantes. A visualização mostrou onde a evolução se altera, mas Lucas achou o conjunto muito carregado para investigar padrões. As legendas 10/90/10 e a sobreposição foram os problemas principais.

### Célula 22 — rotular os pares e tornar legível a comparação

**A é a missão com menor energia no ano 5**, dentro do próprio par. B é a inversa. “Perder” quer dizer estar abaixo da outra curva no quinto ano. É possível que ambas estejam ganhando energia. O critério é a diferença **na troca**, e não ficar atrás em todos os instantes anteriores. Tolerância de empate **0,001 km²/s²**. Usamos \(\Delta\varepsilon(t)=\varepsilon_A(t)-\varepsilon_B(t)\).

- Tabela com 28 linhas, IDs 01–28, condição de A nas duas metades, \(\Delta\varepsilon\) na troca e no fim e classificação.
- Mapa de cores com uma linha por par, agrupadas pelas propriedades que mudam. Vermelho para A atrás, branco perto do empate e azul para A à frente. A linha vertical marca a troca. Escala de cor simétrica logarítmica, com parte linear perto de zero. Use a tabela para separar ultrapassagem expressiva de cruzamento por margem pequena.
- Sete painéis com o **semieixo elíptico de A**, quatro curvas por painel no conjunto atual. A curva termina no primeiro instante de energia não negativa, com triângulo no tempo interpolado de passagem. Faixa vertical comum de 0,9 a 100 UA em log, apenas limite de apresentação. A nota explicativa que ocupava o último quadrante foi removida a pedido. Os outros painéis e o mapa dão contexto para identificar cada caso.
- A seleção dos 28 casos exclui as oito referências constantes, pois sua ordem inversa é a mesma. IDs são estáveis para os grupos e o ordenamento atual, e é melhor localizar a condição também pelo triplo P10/P90.

Resultado: **14 A terminaram à frente e 14 terminaram atrás**, apesar de todas fecharem ao menos parte da diferença. A condição de A que muda \(v\) passa de P90 para P10 em todos os casos observados dessa categoria. Isso se refere à trajetória selecionada, e a missão B faz o inverso. As propriedades que mudam podem aumentar ou diminuir, inclusive em sentidos diferentes dentro de um par.

### Célula 23 — investigar a trajetória e fechar o balanço de energia

Foi pedida depois de uma reunião em que Lucas quis entender caso a caso as ultrapassagens e conferir se surgiam de um erro de modelagem. Foi implementada inicialmente para 14 pares e ampliada a pedido para **todos os 28**. O usuário descartou repetir com dois níveis de precisão. A preocupação expressa era a física do código. A célula usa o integrador e as tolerâncias atuais.

- Reconstrói A e B em cada par para obter posição, velocidade, energia e aceleração ao longo do tempo, pois a 21 deixa em memória principalmente tempo e energia. Confere o mesmo estado inicial, ordem inversa das condições, conservação do estado na troca, perfil radial implementado e margens nas células 22 e 23.
- Usa \(\mathbf v_\mathrm{rel}\cdot\mathbf a_\mathrm{vela}\) como potência específica e projeta os dois vetores na base orbital radial/tangencial/normal. Integra separadamente cada metade e compara o trabalho com o ganho de energia. A pequena correção de gravidade vem de usar apenas a massa solar em \(\varepsilon\), enquanto a aceleração relativa inclui o recuo do Sol. O maior resíduo observado é cerca de **\(5{,}7\times10^{-7}\) km²/s²**, bem menor que as margens exibidas. Isso confirma que os ganhos fecham com a força implementada, dentro da configuração analisada.
- A tabela geral acima do seletor mostra **todos os 28**. Colunas de raios na troca, energia na troca, ganhos pós-troca de A e B, instante da última passagem de A para cima de B, margem final, resultado, condição de maior empuxo a 1 UA, componente com maior trabalho extra e resíduo do balanço. O instante fica indefinido quando A nunca passa B na segunda metade.
- **RECOVERY_CASE = 1** no começo da 23 define o caso inicial. Pode-se usar, por exemplo, 4, 15 ou 28. Com o kernel ativo o menu **Caso** seleciona diretamente qualquer ID 01–28, sem nova integração. Menu **Vista** alterna entre **Energia e distância** e **Trajetórias**. O primeiro mostra três painéis compactos: distâncias, diferença de energia e ganho desde a troca, com a opção de mostrar trabalho por componente. A vista de trajetória projeta no plano orbital inicial, marca o Sol e as posições das duas sondas na troca. A e B mantêm as mesmas cores.
- Para cada caso, a **tabela detalhada** mostra o ganho de energia e o trabalho radial e tangencial de cada missão em cada metade, mais a diferença A−B na segunda metade. O usuário pediu remover a coluna **Trabalho normal** porque ela é zero nos casos coplanares. A componente continua no balanço interno. A tabela geral e o seletor ficam acima dos detalhes.

### Célula 24 — diferença em semieixo maior

Primeiro foi feita uma dispersão em **energia**: x era a desvantagem de A no ano 5 e y quanto A ganhou a mais do que B na segunda metade. A diagonal era o empate. Muitos pontos perto da diagonal davam impressão de empate quase geral. A pedido, o gráfico foi **substituído**, na mesma célula, por semieixo maior. Primeiro mostrou os 21 pares elípticos; agora inclui todos os 28.

- Fórmula de semieixo osculador **assinado**: \(a=-\mu/(2\varepsilon)\). Distância instantânea ao Sol \(r\) e semieixo \(a\) são conceitos distintos. Para \(\varepsilon<0\), \(a>0\) na elipse. No limite parabólico \(\varepsilon=0\), não há semieixo finito. Para \(\varepsilon>0\), o semieixo assinado é negativo na hipérbole.
- O eixo x atual é **linear**, \(x=a_B(5)-a_A(5)\). O eixo y é **logarítmico simétrico**, linear perto de zero, com \(y=[a_A(10)-a_A(5)]-[a_B(10)-a_B(5)]\). Ambos em UA. A curva tracejada é \(y=x\) nas unidades originais e fica curva pela escala do eixo y. Pela identidade \(y-x=a_A(10)-a_B(10)\), acima dela A tem maior **valor assinado** final, abaixo menor. Cor marca a comparação final, e triângulo identifica que uma ou ambas atingiram energia não negativa na segunda metade. São comparações de valores na troca e no fim. Nas passagens por zero, seria incorreto interpretar a diferença entre extremos como crescimento contínuo de um mesmo semieixo finito. Para hipérboles, maior valor assinado quer dizer menos negativo, e não maior módulo ou maior distância ao Sol.
- Os sete pares em que as duas atingiram energia não negativa após a troca são **03, 07, 12, 13, 20, 24 e 26**. Ambas terminam hiperbólicas em cada um. A tabela inferior que chegou a mostrar o ranking desses sete foi **removida a pedido**. Para referência, os valores finais que tinham sido conferidos são:

| Caso | \(a_A\) final, UA | \(a_B\) final, UA | \(a_A-a_B\), UA |
|---|---:|---:|---:|
| 03 | −2,6510 | −1,3333 | −1,3177 |
| 07 | −2,5532 | −1,3187 | −1,2346 |
| 12 | −1,4876 | −1,5116 | +0,0240 |
| 13 | −1,7072 | −1,4395 | −0,2677 |
| 20 | −1,5118 | −1,5280 | +0,0162 |
| 24 | −1,5109 | −1,5217 | +0,0108 |
| 26 | −1,5180 | −1,5314 | +0,0134 |

Entre os 21 elípticos, o caso 15 começa com semieixo de A **0,1485 UA menor** na troca e termina **5,4602 UA maior**. O caso 01 termina **5,1270 UA** à frente e o 05 **2,3752 UA**. Alguns pares continuam praticamente sobre o empate, como 04, cuja margem é **+0,000086 UA**. Perto de energia zero, pequenas diferenças de energia produzem diferenças grandes de semieixo. A mudança de métrica favorece a interpretação orbital e visual. Ela não é uma evidência independente, pois \(a\) deriva de \(\varepsilon\).

## Resultados que explicam a recuperação

### Caso 01 — por que não compensa exatamente

Configuração de A **10/10/10 → 90/10/10**. B faz o contrário. As duas partem de 1 UA. Os ganhos por metade são:

| Trecho | A | B |
|---|---:|---:|
| Anos 0–5 | 206,326 com a condição mais fraca | 334,108 com a condição mais forte |
| Anos 5–10 | 196,020 com a condição mais forte | 30,359 com a condição mais fraca |
| Total | 402,346 | 364,468 |

Valores em km²/s². B tira **138,09** a mais do vento forte que A. A tira **175,97** a mais do vento fraco que B. A segunda diferença supera a primeira, dando **+37,879** para A. No ano 5, A está a **2,105 UA** e B a **4,515 UA**. A devia **127,783**, ganha **165,661 a mais** que B depois da troca e cruza a igualdade no ano **8,034**. A intuição do usuário de que B aproveitaria melhor o vento forte quando parte a 1 UA está correta neste exemplo. O que fecha o resultado é o aproveitamento muito diferente do trecho de vento fraco. Os cinco anos com uma condição não têm ganho fixo independentemente do estado em que começam.

Depois da troca, o trabalho radial de A foi **117,668** e de B **18,896**, dando **98,772 extras** para A. Os trabalhos tangenciais foram **78,352** e **11,463**, dando **66,890 extras**. Isso explica por onde entrou a energia recuperada, sem transformar o rótulo “radial” em um critério de ultrapassagem.

O **caso 04** exemplifica o outro extremo: A estava a 1,069 UA, B a 1,201 UA e a diferença era −45,431 km²/s² na troca. No fim, a margem é só **+0,024097** e a última ultrapassagem ocorre perto do ano **9,997**. Na recuperação, trabalho radial extra ≈ **1,71** e tangencial extra ≈ **43,75**. Resultados com o mesmo sinal podem ter mecanismos dominantes diferentes e margens de ordens de grandeza distintas.

### Caso 15 — total da missão e diferença após a troca

A começa **10/90/10 → 90/10/10**. As duas começam com velocidade radial zero e tangencial **29,78 km/s**. O empuxo radial é maior, mas a potência depende também do movimento na direção da força. No começo, o empurrão radial instantaneamente não faz trabalho. A fronteira de cinco anos encontra A já com velocidade radial **5,84 km/s** e tangencial **11,48 km/s**. O empuxo radial é cerca de quatro vezes o tangencial, então a contribuição instantânea radial já é maior nessa fase.

| Intervalo | Sonda | Trabalho radial | Trabalho tangencial |
|---|---|---:|---:|
| 0–5 | A | 129,17 | 200,76 |
| 0–5 | B | 139,84 | 194,27 |
| 5–10 | A | 75,80 | 22,41 |
| 5–10 | B | 69,23 | 21,12 |

Em km²/s². O tangencial é maior na primeira metade e no total de dez anos para cada missão. Já o **trabalho extra A−B na segunda metade** é predominantemente radial, cerca de **6,57 radial** contra **1,30 tangencial**. A classificação da tabela geral trata dessa segunda comparação. A ultrapassa em torno de **7,308 anos** e termina **3,689 km²/s²** à frente. Nesta saída, entre os 14 vencedores, 8 têm componente extra predominante radial e 6 tangencial. Há também derrotas com extra radial dominante. Usar essa coluna só para explicar o mecanismo ao abrir um par, depois de identificar o que diferencia os resultados.

### Qual padrão procurar agora

1. **Compare condições fortes idênticas.** Com o vento forte **90/90/10**, A termina à frente em **todos os quatro pares** cujo vento fraco tem \(v=\mathrm{P90}\), casos **12, 20, 24 e 26**, com margens de cerca de 2,09 a 4,73 km²/s². Com o mesmo vento forte e \(v=\mathrm{P10}\) na condição fraca, A termina atrás nos três pares **03, 07 e 13**, por 48,32 a 165,36 km²/s². Esse padrão é condicional. Por exemplo, com o vento forte **10/90/10**, os quatro casos que começam a metade fraca em \(v=\mathrm{P90}\) (**10, 19, 22, 27**) ficam atrás. Logo, a velocidade isolada não dá uma regra para todos os casos.
2. **Abra 03 e 20 no seletor.** A começa com densidade P10 e temperatura P90 em ambos. Muda apenas a velocidade inicial, de P10 no 03 para P90 no 20. A recebe o mesmo 90/90/10 no ano 5. B tem a mesma primeira metade nos dois, inclusive **22,553 UA** na troca. No 03, A está a **4,510 UA**, deve **402,504**, e na segunda metade A e B ganham **281,093** e **43,946**. Ao final A fica **165,358 atrás**. No 20, A está a **1,069 UA**, deve **706,407**, e na segunda metade A e B ganham **711,072** e **1,557**. A termina **3,108 à frente**. A troca da velocidade fraca aumenta o déficit inicial em cerca de **303,903**, mas aumenta a recuperação posterior em cerca de **472,37**, combinando **429,98** de ganho adicional de A e **42,39** de ganho a menos de B. Essa diferença explica a mudança de margem entre os dois pares. O próximo passo é olhar os perfis de potência e as trajetórias para explicar os números, especialmente por que o mesmo vento forte produz ganhos tão diferentes em A.
3. **Use 01 × 03 para outra comparação controlada.** Ambos sobem densidade de P10 a P90 mantendo velocidade P10. O 01 fixa temperatura P10 e o 03 fixa P90. O 03 recupera mais em termos absolutos (~237,15 contra ~165,66), mas tem atraso muito maior (~402,50 contra ~127,78) e fica atrás. “Recuperou bastante” e “ultrapassou” são afirmações diferentes.
4. A dispersão que usa atraso e ganho serve para localizar casos e ler a margem. A relação entre esses valores e o resultado final é uma identidade contábil, e não uma regra de previsão. O objetivo é descobrir o que, no **vento e no estado da sonda**, explica as magnitudes dos dois termos. A razão de raios pode quantificar a diferença na lei radial, mas o raio isolado e o sinal da diferença de raios não bastam. Compare trechos com o mesmo vento, seus estados no início e o trabalho acumulado. O ideal para a reunião é uma tabela curta mais um par por figura, como o seletor existente.
5. **Separar ensaio controlado e previsão histórica.** Há padrões claros em combinações sintéticas e dentro do modelo. A escolha de janelas ideais de lançamento ainda depende de um critério de sucesso da missão e de testar o padrão contra séries reais. Ter energia final maior, cruzar 1,524 UA mais cedo e alcançar determinada distância são objetivos distintos. Se acordarem uma métrica, a análise histórica pode voltar a ser uma medida de desempenho em janelas, com cobertura de dados e condições explicitadas.

## Contexto de apresentação e congresso

- O resumo anterior está em **C:/Users/abreu/UFMG/IC-MC/Resume_CBDO.pdf**, fora do repo. Título anterior **Dynamics and Parametric Study of Electric Sails in N-Body Systems**. Era para o XXIII CBDO, 7–11 de dezembro de 2026, Volta Redonda. O texto era prospectivo e descrevia parar a integração em 1,524 UA. O trabalho evoluiu para missões de duração fixa e resultados concretos, incluindo perfis históricos, sensibilidade e varredura de tensão.
- Para o **7th SciTech Forum on Space Engineering and Operations Support**, o formulário aberto no Brave era o ConfChair, em https://confchair.org/call_for_papers/scitech2026/submit?lang=en. Foi preenchido com cinco autores, todos no Brasil. UFMG para Alejandro, Maria Cecilia, Pedro e João Gabriel. **Universidade Estadual Paulista “Júlio de Mesquita Filho”** para Lucas. As cinco caixas de autor correspondente foram marcadas a pedido. Maria Cecilia ficou como apresentadora no formulário. O tópico escolhido e conferido foi **Space Power & Propulsion**. Space Flight Mechanics & Mission Design também tinha relação, mas o resumo enfatizava desempenho propulsivo, empuxo, vento e tensão.
- Último título conferido: **Dynamics and Parametric Study of Electric Solar Wind Sails**. O resumo final da etapa ficou em inglês, **326 palavras**, em prosa, dentro do requisito do congresso de 300–500 palavras. Houve revisão iterativa de fluidez e corte de detalhes como enumeração de testes, equações e números secundários. O usuário pediu retirar a ressalva final. Ficaram o objetivo, o método geral, a diferença entre perfis históricos e condições controladas, a resposta não monotônica à velocidade e o deslocamento do máximo de empuxo com a tensão. Palavras-chave preenchidas: **Electric solar wind sail**, **Solar wind variability**, **Orbital dynamics**, **Specific orbital energy**, **Parametric analysis**.
- O usuário pediu deixar a submissão sem enviar durante aquela etapa. O último estado observado foi formulário preenchido e sem submissão efetivada nesta conversa. Os ensaios de cinco mais cinco anos são posteriores ao resumo que estava na aba. Se o congresso voltar ao foco, verifique a versão atual antes de reaproveitar os detalhes ou atualizar o resumo.

## Referência numérica dos 28 pares

Tabela extraída da saída geral salva da célula 23, ordenada pelos IDs da célula 22. Raios em UA. Energias e ganhos em km²/s². O vento está na ordem n/T/v. B segue a ordem inversa de A.

| Caso | Condições de A | r A na troca | r B na troca | Δε na troca | Ganho A depois | Ganho B depois | Δε final | Última ultrapassagem (ano) | Maior trabalho extra de A |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 01 | 10/10/10 → 90/10/10 | 2.105 | 4.515 | -127.783 | 196.020 | 30.359 | 37.879 | 8.034 | Radial |
| 02 | 10/10/90 → 90/10/90 | 1.038 | 1.128 | -28.919 | 41.984 | 13.097 | -0.032 | — | Tangencial |
| 03 | 10/90/10 → 90/90/10 | 4.510 | 22.553 | -402.504 | 281.093 | 43.946 | -165.358 | — | Radial |
| 04 | 10/90/90 → 90/90/90 | 1.069 | 1.201 | -45.431 | 64.870 | 19.415 | 0.024 | 9.997 | Tangencial |
| 05 | 10/10/10 → 10/90/10 | 2.105 | 4.510 | -123.608 | 178.873 | 28.574 | 26.691 | 8.427 | Radial |
| 06 | 10/10/90 → 10/90/90 | 1.038 | 1.069 | -10.423 | 24.558 | 14.112 | 0.023 | 9.988 | Tangencial |
| 07 | 90/10/10 → 90/90/10 | 4.515 | 22.553 | -398.329 | 283.323 | 47.643 | -162.649 | — | Radial |
| 08 | 90/10/90 → 90/90/90 | 1.128 | 1.201 | -26.936 | 60.362 | 33.374 | 0.053 | 9.989 | Tangencial |
| 09 | 10/10/90 → 10/10/10 | 1.038 | 2.105 | -190.718 | 197.780 | 5.589 | 1.473 | 9.929 | Tangencial |
| 10 | 10/90/90 → 10/90/10 | 1.069 | 4.510 | -303.903 | 299.174 | 0.779 | -5.508 | — | Tangencial |
| 11 | 90/10/90 → 90/10/10 | 1.128 | 4.515 | -289.582 | 286.292 | 2.280 | -5.569 | — | Tangencial |
| 12 | 90/90/90 → 90/90/10 | 1.201 | 22.553 | -660.975 | 670.418 | 4.708 | 4.735 | 9.861 | Radial |
| 13 | 10/10/10 → 90/90/10 | 2.105 | 22.553 | -526.112 | 497.195 | 19.403 | -48.319 | — | Radial |
| 14 | 10/10/90 → 90/90/90 | 1.038 | 1.201 | -55.855 | 67.387 | 11.622 | -0.090 | — | Tangencial |
| 15 | 10/90/10 → 90/10/10 | 4.510 | 4.515 | -4.175 | 98.207 | 90.344 | 3.689 | 7.308 | Radial |
| 16 | 10/90/90 → 90/10/90 | 1.069 | 1.128 | -18.496 | 40.289 | 21.882 | -0.089 | — | Tangencial |
| 17 | 90/10/90 → 10/10/10 | 1.128 | 2.105 | -161.799 | 178.301 | 16.096 | 0.406 | 9.980 | Tangencial |
| 18 | 10/10/90 → 90/10/10 | 1.038 | 4.515 | -318.501 | 314.435 | 0.630 | -4.695 | — | Tangencial |
| 19 | 90/90/90 → 10/90/10 | 1.201 | 4.510 | -258.471 | 251.416 | 3.578 | -10.633 | — | Tangencial |
| 20 | 10/90/90 → 90/90/10 | 1.069 | 22.553 | -706.407 | 711.072 | 1.557 | 3.108 | 9.909 | Radial |
| 21 | 10/90/90 → 10/10/10 | 1.069 | 2.105 | -180.295 | 191.262 | 9.368 | 1.600 | 9.925 | Tangencial |
| 22 | 10/10/90 → 10/90/10 | 1.038 | 4.510 | -314.326 | 311.979 | 0.403 | -2.749 | — | Tangencial |
| 23 | 90/90/90 → 90/10/10 | 1.201 | 4.515 | -262.646 | 268.026 | 4.478 | 0.903 | 9.957 | Radial |
| 24 | 90/10/90 → 90/90/10 | 1.128 | 22.553 | -687.911 | 692.760 | 2.763 | 2.086 | 9.939 | Radial |
| 25 | 90/90/90 → 10/10/10 | 1.201 | 2.105 | -134.863 | 159.658 | 25.849 | -1.054 | — | Tangencial |
| 26 | 10/10/90 → 90/90/10 | 1.038 | 22.553 | -716.830 | 720.309 | 0.914 | 2.564 | 9.925 | Radial |
| 27 | 90/10/90 → 10/90/10 | 1.128 | 4.510 | -285.407 | 277.780 | 1.677 | -9.304 | — | Tangencial |
| 28 | 10/90/90 → 90/10/10 | 1.069 | 4.515 | -308.077 | 302.720 | 1.149 | -6.506 | — | Tangencial |

## Marcos no Git

| Commit | Marco |
|---|---|
| c3678db | Novo notebook de perfil real e nova tabela desde 1963 |
| 4d9735c | Correção radial e do referencial orbital |
| afda6bf | Dispersão de diferença de energia para datas de lançamento |
| 745dbf7 | Passada de clareza e organização |
| 8373972 | Análises de extremos, tensão e propriedades |
| d6311b2 | Variação da ordem das condições na missão |
| ebf7520 | Visualização dos 28 pares e recuperação |
| 24cab80 | Análises recentes de A−B e semieixo |

Use os commits como referência histórica. As últimas edições da visualização estão no arquivo da cópia de trabalho.
