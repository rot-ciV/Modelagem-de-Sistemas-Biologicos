Relatório — Algoritmos em Grafos Aplicados à Modelagem de Sistemas Biológicos
1. Do grafo ao sistema de EDOs
O gerador lê o JSON e aplica exatamente os templates da Seção 3 do enunciado:

Tipo de aresta	Termo gerado
A +→ B (plus)	+ rate·A·f(Pos,Neg) em B
A -→ B (minus)	− rate·A·B·f(Pos,Neg) em B
A -+→ B (diff)	+ rate·A·f em B e − rate·A·f em A
A +→ A (auto_plus)	+ rate·A·f em A
A -→ A (auto_minus)	− rate·A·f em A
com f(Pos,Neg) = (∏_{p∈Pos} p) · ∏_{n∈Neg} 1/(1 + K_n·n).

Validação — as equações geradas batem com as do enunciado
Modelo	EDOs geradas pelo código	Confere?
Ex. 1	dA = −k1·A ; dB = k1·A − d_B·B	✅
Ex. 2	dA = r_A·A − k2·B·A ; dB = k1·A − d_B·B	✅
Ex. 3	dS = r_S·S − k_diff·R·S ; dP = k_diff·R·S − d_P·P ; dR = r_R·R − k_inh·P·R	✅
Ex. 4	dV = p_V·I − c_V·V ; dI = β·V − k_kill·T·I ; dC = k_C·I − d_C·C ; dT = k_T·C + r_T·T·C − d_T·T	✅
2. Desafio 1 — métrica de influência
2.1 Definição: Influência de Sinal (IS)
Redes biológicas são assinadas — somar caminhos "cegamente" faz um ativador e um inibidor se cancelarem. A métrica precisa:

tratar sinal (ativação ≠ inibição);

considerar caminhos indiretos (o efeito de A sobre D via B→C importa);

valorizar realimentação (um nó dentro de um laço positivo amplifica tudo);

tratar moduladores Pos/Neg como elos de influência (em Ex. 3 o efeito de R sobre P só existe como modulação!).

Construa a matriz assinada e ponderada:

W
i
j
=
∑
arestas 
i
→
j
σ
e
⋅
r
a
t
e
e
,
σ
e
=
+
1
 (plus/diff/auto+)
;
  
−
1
 (minus/auto−)
W 
ij
​
 =∑ 
arestas i→j
​
 σ 
e
​
 ⋅rate 
e
​
 ,σ 
e
​
 =+1 (plus/diff/auto+);−1 (minus/auto−)

Moduladores entram como arcos: se Pos = [R] numa aresta S→P, adiciona-se R→P com o mesmo sinal e peso.

Decomponha W = W⁺ − W⁻ (partes positiva e negativa) e calcule a série de Katz truncada:

S
±
=
∑
k
=
1
K
α
k
(
W
±
)
k
,
α
=
0,85
ρ
(
W
+
+
W
−
)
S 
±
 =∑ 
k=1
K
​
 α 
k
 (W 
±
 ) 
k
 ,α= 
ρ(W 
+
 +W 
−
 )
0,85
​
 

(A escolha de α garante convergência — Perron-Frobenius, pois W⁺,W⁻ ≤ |W| — e a normalização por ρ faz a métrica ser invariante a escala das taxas: só a topologia relativa importa.)

Influência de Sinal:

  
I
S
(
v
)
=
∑
j
∣
S
v
j
+
+
S
v
j
−
∣
  
IS(v)= 
j
∑
​
  
​
 S 
vj
+
​
 +S 
vj
−
​
  
​
 
​
 

com duas leituras auxiliares:

Polaridade pol(v) = (Σ_j S⁺ − Σ_j S⁻)/(Σ_j S⁺ + Σ_j S⁻) → ativador líquido (+) ou supressor líquido (−);

Receptividade REC(v) = Σ_i |S_{iv}| → quão vulnerável o nó é.

O k-ésimo termo da série soma todos os caminhos de comprimento k — logo a métrica captura exatamente o que as Questões 2–5 pedem (caminhos e ciclos), decaídos pelo comprimento.