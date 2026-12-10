# Roteiro de Execucao — IHMPC nos 6 Tanques Esfericos (LIC/EQ/UFRJ) — v5 (Planta Real)

Pacote limpo exclusivo para operacao na bancada real via **OPC DA (OpenOPC / Intellution iFIX)**, contendo **4 arquivos Python** (`config.py`, `planta.py`, `controle.py` e `ferramentas.py`) com **amostragem direta de segundo em segundo (`TS = 1.0` s)** e **partida direta em malha fechada (`t = 0.0` s)**:

1. **Leitura direta a cada 1.0 s (sem rajada, sem media aparada, sem atraso pos-escrita e sem clip)**: a cada segundo o laco faz 1 leitura dos sensores (`planta.ler()`), atualiza o EKF, calcula o IHMPC e escreve nas 4 bombas.
2. **EKF + IHMPC ativos logo do inicio (`t = 0.0` s, sem tempo de aquecimento)**: nao ha etapa previa em malha aberta; o estimador EKF e o controlador IHMPC ja entram operando em malha fechada desde o primeiro segundo.
3. **Escolha livre dos tanques controlados em 1 linha (`TANQUES_CONTROLADOS` no `config.py`)**: padrao `["TK3", "TK4"]`, suportando qualquer par valido (ex.: `["TK5", "TK6"]`, `["TK1", "TK2"]`) com ajuste automatico da matriz `C`, EKF, integradores de offset, logs e graficos.
4. **Grafico de resultados em 5 linhas x 2 colunas**, incluindo os **plots de $\alpha_1$ e $\alpha_2$ medidos pelos FTs** comparados aos valores nominais (`ALPHA1` e `ALPHA2`).
5. **Bombas boas e bombas quase sem vazao mesmo em 100%**: limites das bombas virtuais derivados automaticamente de `CAL_BOMBA`.
6. **Sem vazamentos, sem identificacao de valvulas (`K_VALV = 33.1` fixo) e sem parada automatica por nivel alto** (`H_AVISO_ALTO` gera apenas `print`).

---

## Visao Geral dos Arquivos

| Arquivo | O que faz | Quando editar |
| :--- | :--- | :--- |
| `config.py` | Centraliza **todos** os parametros: `TS = 1.0`, `TANQUES_CONTROLADOS`, IP/servidor iFIX, `CAL_NIVEL`, `CAL_BOMBA`, `ALPHA1`/`ALPHA2`, `SP_PROGRAMA`, sintonia do EKF e `H_AVISO_ALTO`. | **Unico arquivo editado no laboratorio.** |
| `planta.py` | Equacoes fisicas das 6 esferas, selecao dinamica dos tanques controlados, `Conversor` e cliente `TagsOPC` (OpenOPC / iFIX). | Nao precisa editar. |
| `controle.py` | Filtro de Kalman Estendido (`EKF`), controlador `IHMPC` e laco principal de segundo em segundo (`ihmpc` desde `t = 0.0` s) com gravacao em CSV (`log_ihmpc.csv`). | Nao precisa editar. |
| `ferramentas.py` | Utilitarios CLI em 1 Hz: `listar_opc`, `teste_opc`, `checar_bombas`, `monitor`, `mapear`, `cal_nivel`, `curva_bomba` e `plotar` (5x2 com $\alpha_1$ e $\alpha_2$). | Nao precisa editar. |

---

## Como Trocar os Tanques Controlados

No `config.py`, edite apenas:

```python
TANQUES_CONTROLADOS = ["TK3", "TK4"]   # ou ["TK5", "TK6"], ["TK1", "TK2"], etc.
```

* `EKF_MEDIDAS`, `EKF_PARAMETROS` e `SENSORES_AVISO_ALTO` ficam em `None` por padrao e se ajustam automaticamente ao par escolhido.
* **Pares bloqueados (singulares em regime permanente):** `["TK3", "TK5"]` e `["TK4", "TK6"]` (o tanque inferior recebe apenas a saida do superior).
* **Dica para `["TK5", "TK6"]`:** como sao 3 esferas em serie, a dinamica e mais lenta; vale subir `M_HORIZONTE` para `45` e calibrar `TK5` e `TK6` com `cal_nivel`.
* **Dica para `["TK1", "TK2"]`:** os niveis maximos sao menores; rode `python ferramentas.py checar_bombas` antes de definir `SP_PROGRAMA`.

---

## Passo a Passo de Execucao na Bancada Real

### Passo 1 — Testar comunicacao e readback OPC DA
Confira `OPC_HOST`, `OPC_SERVER` e `PREFIXO` no `config.py` e execute:
```powershell
python ferramentas.py teste_opc P1 20
```

### Passo 2 — Levantar/conferir `CAL_BOMBA` e checar os gargalos das bombas
Se precisar levantar a curva de uma bomba (`% -> cm^3/s`):
```powershell
python ferramentas.py curva_bomba P1 0 20 40 60 80 100
```
Depois de colar `CAL_BOMBA` no `config.py`, verifique a capacidade maxima e os niveis alcancaveis:
```powershell
python ferramentas.py checar_bombas
```

### Passo 3 — Calibrar os dois tanques controlados (60 s = 60 leituras de 1 s por ponto)
```powershell
python ferramentas.py cal_nivel TK3 60
python ferramentas.py cal_nivel TK4 60
```
*(Substitua `TK3`/`TK4` pelos tanques definidos em `TANQUES_CONTROLADOS` e cole `CAL_NIVEL` e `EKF_R` no `config.py`.)*

### Passo 4 — Rodar o controle IHMPC na bancada real
```powershell
python controle.py
python ferramentas.py plotar
```
O sistema ja inicia em malha fechada em `t = 0.0 s` buscando os set-points de `SP_PROGRAMA`. Durante o ensaio, voce pode mudar os set-points ao vivo editando `sp.txt` (ex.: `13.0 15.0`). Pressione `Ctrl+C` a qualquer momento para encerrar e zerar automaticamente as 4 bombas.
