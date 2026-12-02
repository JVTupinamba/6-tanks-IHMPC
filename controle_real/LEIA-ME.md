# IHMPC na planta real de 6 tanques: roteiro para o laboratório

## O que tem nesta pasta

| Arquivo | Para que serve |
|---|---|
| `config.py` | **Todos** os parâmetros: modo, OPC (URL e NodeIds), calibrações, modelo, sintonia, estimador, segurança. É o único arquivo a editar no laboratório. |
| `modelo.py` | Modelo não linear com parâmetros ($f_{k1..6}$, $f_{b1,2}$, vazamentos), estacionário e alvo explícitos, linearização, ZOH e `mincond`. |
| `controlador.py` | Classe `EKF` (estados e parâmetros) e classe `IHMPC`: modelo linear fixo, alvo com os parâmetros estimados, pesos por escalonamento ótimo e QP condensado. |
| `io_planta.py` | Leitura e escrita da planta: `TagsOPC` (real) ou `TagsSimulados` (ensaio), e o `Conversor` (calibrações e α → 4 bombas). |
| `rodar_controle.py` | Laço principal: manual → automático, segurança, registro em CSV. |
| `plotar_log.py` | Gráficos de um log. |
| `identificacao.py` | Ensaios antes do controle: `monitor`, `curva_bomba`, `patamar` (estima os $k_i$). |
| `opc_explorar.py` | Lista a árvore do servidor OPC e os NodeIds (**só leitura**). |
| `servidor_opc_simulado.py` | Servidor OPC UA falso, com a planta simulada por trás, para ensaiar o caminho OPC inteiro. |

Instalação, uma vez: `pip install numpy scipy matplotlib asyncua`

## Como o controle funciona (resumo)

1. **α fixo com 4 bombas.** O controlador calcula as duas bombas virtuais $(q_1, q_2)$. O `Conversor` divide cada uma entre as duas bombas físicas:
   - P1 → TK1: $\alpha_1 q_1$
   - PA → TK4: $(1-\alpha_1)q_1$
   - P2 → TK2: $\alpha_2 q_2$
   - PB → TK3: $(1-\alpha_2)q_2$

   A vazão desejada de cada bomba vira comando (% de potência, por exemplo) pela curva de calibração `CAL_BOMBA`.
2. **Estimador: EKF** (Seção 13 do notebook). O estado é aumentado com os parâmetros de `EKF_PARAMETROS`. A previsão usa o modelo não linear e a covariância usa o Jacobiano. A correção usa os níveis de `EKF_MEDIDAS`. Ao ligar, o programa imprime o posto da matriz de observabilidade; se não for cheio, reveja a escolha.
   - **Padrão: os 6 fatores de válvula, $f_{k1}$ a $f_{k6}$.** São tantos parâmetros quantas medidas, então o EKF reproduz as 6 medidas em regime e **o offset é zero qualquer que seja a origem do erro**: curva da bomba, válvula, vazamento. O preço é a interpretação: os $f_k$ viram "coeficientes **efetivos**". Por exemplo, uma bomba que entrega 20 % menos aparece como válvulas cerca de 25 a 30 % "mais abertas", e esse valor muda um pouco com o ponto de operação. Testado na simulação, com bombas cerca de 20 % fora da calibração, válvulas até 8 % diferentes e um vazamento de 10 cm³/s no TK4 em t = 1200 s: sem offset.
   - **Como na tarefa do VdV:** `EKF_PARAMETROS = ["f_k3", "f_b2", "delta4"]`. Os valores estimados têm significado físico, mas o offset só some se o erro da planta tiver essa estrutura. Na mesma simulação (em que o erro está em todas as bombas e válvulas), sobrou cerca de 0,14 cm de offset em $h_3$.
   - **Sensor dos tanques do topo fora da faixa:** tire 0 e 1 de `EKF_MEDIDAS`, e `f_k1` e `f_k2` de `EKF_PARAMETROS`. O EKF passa a estimar $h_1$ e $h_2$ pelo modelo.
3. **Alvo.** É o estacionário do modelo não linear com os parâmetros estimados $\hat\theta$, em forma fechada (um sistema 2×2). Se o set-point for inalcançável, o alvo vai ao ponto alcançável mais próximo e o log marca `alcancavel = 0`.
4. **IHMPC** da Seção 7 do notebook. Os pesos vêm do `mincond`: $Q_y=\text{diag}(L^2)$ e $R_u=\rho\,\text{diag}(1/R^2)$. O único parâmetro de sintonia é `RHO`. O QP condensado é resolvido por L-BFGS-B com gradiente analítico, em poucos milissegundos.
5. **Segurança.**
   - Nível acima de `H_ALARME_ALTO`, leitura inválida, 3 falhas seguidas de OPC ou Ctrl+C: **bombas a zero** (estado seguro, porque os tanques só esvaziam).
   - Variação máxima por amostra limitada por `DU_MAX`.
   - Fim normal: as bombas voltam a `U_REF`.

**Ensaiado aqui:**
- simulação direta, com a planta diferente do modelo e um vazamento não medido: offset zero com o EKF padrão;
- caminho OPC completo contra o servidor simulado: leitura, escrita, troca de set-point pelo `sp.txt` e alarme de nível alto zerando as 4 bombas pelo OPC.

## Hoje, em casa (15 min)

1. `python rodar_controle.py` com `MODO = "simulacao"`, depois `python plotar_log.py`.
2. Ensaio OPC em dois terminais:
   - `python servidor_opc_simulado.py 20` (planta 20 vezes mais rápida);
   - no `config.py`: `MODO = "opc"`, `TEMPO_REAL = True`, `FATOR_TEMPO = 20.0`. Depois `python rodar_controle.py`.
   - **Volte `FATOR_TEMPO = 1.0` antes do laboratório.**

## No laboratório, nesta ordem

### 0. Antes de ligar qualquer coisa
- [ ] Saber onde se desligam as bombas no painel. É o plano B se o OPC cair.
- [ ] Reservatório inferior com água suficiente. As 6 válvulas de saída abertas, na posição que será usada (anotar).
- [ ] Perguntar ao responsável:
  - o servidor é **OPC UA** (`opc.tcp://...`)? Se for OPC DA (clássico, Windows), o `TagsOPC` precisa ser trocado; ver "Pontas soltas";
  - qual é a URL, e se há usuário e senha;
  - o SCADA precisa estar em modo "remoto" para aceitar comandos externos? O SCADA pode sobrescrever o comando.

### 1. Descobrir os sinais (só leitura)
- [ ] `config.py`: `MODO = "opc"`, `OPC_URL = ...`. Rodar `python opc_explorar.py` e anotar os NodeIds dos 6 níveis, das 4 vazões e dos 4 comandos de bomba.
- [ ] Preencher `NODES_NIVEL`, `NODES_VAZAO`, `NODES_BOMBA` e `TIPO_COMANDO_OPC` (aparece entre parênteses no explorador).
- [ ] `python opc_explorar.py --ler`: conferir que os valores mudam e em que unidade estão (cm? mA? %? contagens?).

### 2. Conferir qual bomba vai para qual tanque (essencial)
- [ ] Com `python identificacao.py monitor` aberto, dar um comando pequeno a **uma** bomba de cada vez (pelo SCADA ou com `curva_bomba` de um ponto só) e ver **qual tanque sobe**. Convenção do código: P1 → TK1, P2 → TK2, PA → TK4, PB → TK3. Se a mangueira estiver diferente, troque os NodeIds de lugar.

### 3. Calibrações
- [ ] **Nível**: com o tanque vazio, ler o bruto (dá o offset $b$). Com um nível conhecido medido na régua, obter $a$. Preencher `CAL_NIVEL`. O TCC aponta offset de cerca de 4,5 cm e faixa útil a partir de cerca de 4 cm.
- [ ] **Vazão**: se os medidores já entregam cm³/s, deixe (1, 0). Se entregam L/min, use $a = 1000/60 = 16{,}67$.
- [ ] **Curva das bombas**: `python identificacao.py curva_bomba P1 0 10 20 30 40`, e o mesmo para P2, PA e PB. Colar as linhas impressas em `CAL_BOMBA`. O ensaio para sozinho se um tanque encher.

### 4. Coeficientes das válvulas
- [ ] `python identificacao.py patamar 130 130 1200`. São 20 min. Os níveis precisam estabilizar: confira a linha "deriva no fim".
- [ ] Colar `K_VALV` em `config.py`. Os $k$ de tanques com nível abaixo de cerca de 4 cm não são confiáveis.

### 5. Escolher o ponto de operação (atenção aos tanques do topo)
Com $\alpha$ = (0,3; 0,4), $q$ = 130 e válvulas iguais, TK1 e TK2 ficam em 1 a 2 cm, **abaixo da faixa do sensor**. Há duas saídas:
- **fechar parcialmente as válvulas de TK1 e TK2**, o que sobe $h_1$ e $h_2$ sem mudar $h_3$ e $h_4$. Depois disso, refazer o passo 4;
- **ou usar $\alpha$ = (0,7; 0,6)** (fase não mínima), em que os tanques do topo ficam em 5 a 8 cm. O controle foi testado nos dois casos.

Conferir no início da saída do `rodar_controle.py` a linha `x_ref (modelo)`: nenhum nível perto de 0 ou de 25 cm.

### 6. Rodar o controle
- [ ] `config.py`: `MODO = "opc"`, `TEMPO_REAL = True`, `FATOR_TEMPO = 1.0`.
- [ ] `T_MANUAL = 300` na primeira vez, para a planta assentar em `U_REF` antes do automático. `RHO = 1.0` na primeira vez (conservador). Depois, `0.1`.
- [ ] `SP_PROGRAMA` com degraus pequenos (±1 cm) perto do nível em que a planta estiver.
- [ ] `python rodar_controle.py`.
- [ ] **Mudar o set-point durante o ensaio**: escrever `h3 h4` (por exemplo `14 17`) no arquivo `sp.txt` da pasta.
- [ ] **Parar**: Ctrl+C. As bombas vão a zero.
- [ ] Depois: `python plotar_log.py`. O log fica em `log_ihmpc.csv`; renomeie para não sobrescrever.

### 7. Sinais de problema
| Sintoma | Causa provável | O que fazer |
|---|---|---|
| Algum parâmetro estimado ($f_k$) diverge, vai para muito longe de 1 (abaixo de 0,5 ou acima de 2) ou não para de crescer | bomba ligada ao tanque errado, sinal de nível invertido ou calibração errada | parar; refazer os passos 2 e 3 |
| Parâmetros estimados "tremendo" muito | `EKF_Q_THETA` grande demais | diminuir; se demorarem a convergir, aumentar |
| Comandos sempre no limite | set-point inalcançável (`alcancavel = 0` no log) ou `Q_BOMBA_MAX_UTIL` baixo | set-point mais perto do atual |
| "amostra atrasada" frequente | OPC lento | aumentar `TS` (por exemplo 10 s) |
| Níveis oscilando | `RHO` pequeno demais ou ruído alto | aumentar `RHO`; aumentar `EKF_R` |
| Resposta inversa nos níveis | normal com $\alpha_1+\alpha_2>1$ (zero no SPD) | nada: é a física |

## Pontas soltas (o que não dá para saber daqui)
- **OPC UA × DA.** O código usa OPC UA (`asyncua`). Se o servidor for OPC DA, só a classe `TagsOPC` muda (por exemplo com `OpenOPC`). O resto não.
- **Unidade e tipo dos sinais.** Ficam em `CAL_NIVEL`, `CAL_VAZAO`, `CAL_BOMBA` e `TIPO_COMANDO_OPC`.
- **Restrições de nível no MPC.** Não estão no QP. A proteção é o alarme. Se for preciso, elas entram como restrições lineares sobre $\Phi\tilde x_0+\Gamma \mathbf U$.
