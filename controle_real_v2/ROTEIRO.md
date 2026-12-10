# Roteiro Completo de Execucao — IHMPC nos 6 Tanques Esfericos (LIC/EQ/UFRJ)

Este pacote contem **apenas 4 arquivos Python** (`config.py`, `planta.py`, `controle.py` e `ferramentas.py`), ajustados especificamente para a realidade da sua bancada:

1. **Sensores `TK3` e `TK4` com oscilacao extrema** (leituras isoladas passando de `+30` e caindo abaixo de `-50`, sem depender de valores fixos como `12±20` ou `17±20`).
2. **Bombas boas e bombas quase sem vazao mesmo em 100%** (respeitadas individualmente a partir de `CAL_BOMBA`).
3. **Sem vazamento nos tanques** e **sem identificacao experimental das constantes das valvulas** (`K_VALV = 33.1` fixo do TCC).
4. **Sem protecao de transbordamento e sem parada automatica**: o alarme de nivel alto (`H_AVISO_ALTO`) e **apenas um `print` no terminal**. O sistema nao para por picos de sensor nem por nivel alto — so encerra ao concluir `T_FINAL` ou se voce apertar `Ctrl+C`.

---

## Visao Geral dos Arquivos

| Arquivo | O que faz | Quando editar |
| :--- | :--- | :--- |
| `config.py` | Centraliza **todos** os parametros: modo (`simulacao` ou `opc`), IP/servidor iFIX, `CAL_NIVEL`, `CAL_BOMBA`, `ALPHA1`/`ALPHA2`, `SP_PROGRAMA`, sintonia do EKF e limiar de aviso alto. | **Unico arquivo editado no laboratorio.** |
| `planta.py` | Equacoes fisicas das 6 esferas, `Conversor` (calcula automaticamente o teto real de cada bomba fisica), cliente `TagsOPC`, simulador realista e filtro de rajada (`media_aparada` sem *clip*). | Nao precisa editar. |
| `controle.py` | Filtro de Kalman Estendido (`EKF`), controlador `IHMPC` e laco principal (`aquec` -> `ihmpc`) com gravacao em CSV (`log_ihmpc.csv`). | Nao precisa editar. |
| `ferramentas.py` | Utilitarios de linha de comando: `listar_opc`, `teste_opc`, `checar_bombas`, `monitor`, `mapear`, `testar_acoplamento`, `cal_nivel`, `curva_bomba` e `plotar`. | Nao precisa editar. |

---

## Como Cada Problema da Bancada Foi Resolvido (e Por Que)

### 1. Leituras oscilando muito (`> +30` e `< -50`) sem *clip* e sem travar
* **O que faz:** A cada periodo de amostragem (`TS = 6.0 s`), o programa espera `ATRASO_POS_ESCRITA = 2.5 s` apos alterar o comando das bombas e coleta uma **rajada de 15 leituras rapidas** (`LEITURAS_POR_AMOSTRA = 15`), aplicando **media aparada de 20%** (`FRACAO_APARADA = 0.20`).
* **Como funciona:** As 15 leituras sao ordenadas; as 3 menores e as 3 maiores sao descartadas (eliminando picos extremos isolados), e a media sai das 9 centrais **sem fazer *clip* em `[0, 25]` cm**.
* **Por que:** Fazer *clip* em sensores com ruido grande corta mais de um lado do que do outro e cria um erro permanente (vies) de varios centimetros. A media aparada sem *clip* elimina picos e preserva o valor medio real, que em seguida passa pelo EKF.

### 2. Bombas boas e bombas quase sem vazao mesmo em 100%
* **O que faz:** O `Conversor` le a vazao maxima em 100% de cada bomba diretamente da tabela `CAL_BOMBA` e calcula os tetos reais das duas bombas virtuais:
  $$q_{1,\max} = \min\left(\frac{q_{\max}(P1)}{\alpha_1},\; \frac{q_{\max}(PA)}{1 - \alpha_1}\right), \qquad q_{2,\max} = \min\left(\frac{q_{\max}(P2)}{\alpha_2},\; \frac{q_{\max}(PB)}{1 - \alpha_2}\right)$$
* **Por que:** Se uma bomba fisica satura em 100% entregando pouca vazao e o controlador continuar aumentando a outra bomba do mesmo par, a divisao $\alpha_1, \alpha_2$ deixa de valer. Informando o gargalo real ao QP do IHMPC, o otimizador respeita o limite fisico da bomba fraca.
* **Regra pratica:** Sempre associe a **fracao menor** (`ALPHA1` ou `1 - ALPHA1`, `ALPHA2` ou `1 - ALPHA2`) a bomba mais fraca de cada par, mantendo $\alpha_1 + \alpha_2 \le 0.80$ (fase minima).

### 3. Sem identificacao de valvulas (`K_VALV` fixo) e sem vazamentos
* **O que faz:** Mantem `K_VALV = 33.1` fixo para os 6 tanques e desativa qualquer simulacao de vazamento. O EKF estima os 6 niveis e dois **integradores de offset** (`EKF_PARAMETROS = ["d3", "d4"]`).
* **Por que:** `d3` e `d4` **nao sao vazamentos** nem constantes de valvula — sao apenas a **acao integral do IHMPC** (equivalente ao termo **I** de um controlador PID). Eles absorvem qualquer diferenca estatica entre o modelo nominal e a bancada real para que `h3` e `h4` cravem no set-point com erro estacionario zero. Se quiser testar o modelo puro sem acao integral, basta colocar `EKF_PARAMETROS = []` no `config.py`.

### 4. O que sao os 5 minutos iniciais (`T_AQUECIMENTO = 300.0 s`)
* **O que faz:** Nos primeiros 5 minutos de execucao do `controle.py`, o modo aparece como `aquec` (aquecimento em malha aberta). **Voce nao precisa operar nada manualmente:** o proprio script Python mantem as bombas em uma vazao fixa segura (`U_REF`).
* **Por que:** Se o IHMPC fechasse a malha no segundo zero com sensores muito ruidosos, ele reagiria a oscilacao inicial dando trancos nas bombas. Esses 5 minutos servem para o EKF filtrar o ruido inicial e estabilizar `h_hat` e `(d3, d4)` antes de ligar o IHMPC (`modo = ihmpc`).

### 5. Sem protecao de transbordamento e alarme de nivel alto apenas como `print`
* **O que faz:** Toda logica de desligamento automatico por nivel alto ou leitura fora da faixa foi removida. Se `h_hat` de `TK3` ou `TK4` ultrapassar `H_AVISO_ALTO` (`22.5 cm`), o programa apenas imprime um aviso no terminal e segue operando normalmente.
* **Por que:** Evita interrupcoes indesejadas durante o ensaio. O encerramento acontece apenas ao fim de `T_FINAL` ou quando voce pressionar `Ctrl+C` (que zera as 4 bombas).

---

## Passo a Passo de Execucao

### Passo 0 — Validar offline na simulacao (antes de ir para a bancada)
1. **O que:** Rodar o controlador contra o simulador realista (que ja inclui bombas boas e fracas, ausencia de vazamentos e picos de sensor `> +30` e `< -50`) e gerar o grafico.
2. **Como:** No `config.py`, confirme `MODO = "simulacao"` e `TEMPO_REAL = False`, e execute:
   ```powershell
   python controle.py
   python ferramentas.py plotar
   ```
3. **Por que:** Garante que o ambiente Python esta funcionando, mostra o comportamento esperado do filtro de rajada + EKF + IHMPC e gera `log_ihmpc.png` como referencia visual.

---

### Passo 1 — Colar `CAL_BOMBA` e checar os gargalos das bombas
1. **O que:** Inserir no `config.py` as curvas reais de vazao (`cm^3/s`) versus comando (`%`) das 4 bombas (`P1`, `PA`, `P2`, `PB`) que voce ja levantou.
2. **Como:**
   * Garanta que cada lista de vazoes comece em `0.0` e seja **estritamente crescente** (sem repetir `0.0` na zona morta), terminando na vazao real da bomba em `100%`.
   * Ajuste `ALPHA1` e `ALPHA2` colocando a menor fracao na bomba mais fraca de cada par (`P1` vs `PA`; `P2` vs `PB`).
   * Rode o diagnostico:
     ```powershell
     python ferramentas.py checar_bombas
     ```
3. **Por que:** O comando `checar_bombas` mostra exatamente qual bomba esta limitando `q1` e `q2` e quais sao os niveis maximos nominais (`h3_max`, `h4_max`) que a bancada alcanca. Use esses tetos para escolher set-points viaveis em `SP_PROGRAMA`.

---

### Passo 2 — Testar comunicacao OPC DA e acoplamento bomba/mangueira (3 min)
1. **O que:** Confirmar comunicacao com o iFIX e medir se o acionamento da bomba causa interferencia mecanica imediata nos transmissores de nivel.
2. **Como:** No `config.py`, coloque `MODO = "opc"` e `TEMPO_REAL = True`, e execute:
   ```powershell
   python ferramentas.py teste_opc P1 20
   python ferramentas.py testar_acoplamento PB 35
   ```
3. **Por que:** `teste_opc` verifica latencia e escrita/readback no iFIX; `testar_acoplamento` confirma se os `2.5 s` de `ATRASO_POS_ESCRITA` sao suficientes para amortecer a vibracao da mangueira antes da rajada de leitura.

---

### Passo 3 — Calibrar apenas `TK3` e `TK4` com coleta de 60 segundos (5 min)
1. **O que:** Obter a reta `h [cm] = a * bruto + b` e o ruido real da rajada (`EKF_R`) apenas para os dois tanques controlados.
2. **Como:** Com as bombas ligadas circulando agua, execute:
   ```powershell
   python ferramentas.py cal_nivel TK3 60
   python ferramentas.py cal_nivel TK4 60
   ```
   *(O numero `60` significa **60 segundos** coletando leituras a ~5 Hz em cada um dos dois pontos da regua — ~300 amostras por ponto — para anular a oscilacao do sensor.)*
   Cole os valores impressos de `CAL_NIVEL["TK3"]`, `CAL_NIVEL["TK4"]` e `EKF_R` no `config.py`.
3. **Por que:** Com 300 leituras filtradas por media aparada em cada ponto, o erro da media cai mais de 17 vezes e voce obtem uma calibracao precisa mesmo com picos extremos. Os outros 4 tanques (`TK1`, `TK2`, `TK5`, `TK6`) nao precisam ser calibrados porque nao entram no EKF (`EKF_MEDIDAS = [2, 3]`).

---

### Passo 4 — Rodar o controle IHMPC na bancada real
1. **O que:** Executar o ensaio completo em malha fechada, acompanhar a convergencia e gerar os graficos finais.
2. **Como:**
   * Confira `SP_PROGRAMA` no `config.py` (deixe os set-points abaixo dos niveis maximos mostrados por `checar_bombas`).
   * Inicie o controlador:
     ```powershell
     python controle.py
     ```
   * **Primeiros 5 min (`modo = aquec`):** O proprio script mantem `U_REF` constante enquanto o EKF filtra o ruido e estabiliza `h_hat`.
   * **Apos 5 min (`modo = ihmpc`):** O controlador entra em malha fechada sem salto e passa a seguir `SP_PROGRAMA`. Para alterar os set-points ao vivo durante o teste, crie ou edite o arquivo `sp.txt` com dois numeros separados por espaco (exemplo: `13.0 14.5`).
   * **Encerramento e graficos:** Pressione `Ctrl+C` quando quiser encerrar (as 4 bombas sao zeradas automaticamente) e gere os graficos com:
     ```powershell
     python ferramentas.py plotar
     ```
3. **Por que:** Todo o historico fica gravado em `log_ihmpc.csv` (incluindo extremos brutos, rajada filtrada, estimativa do EKF, vazoes virtuais, comandos `%` de cada bomba e integradores `d3, d4`), pronto para analise e relatorio.
