# Trabalho de Econometria - Bruno Vidigal e Felipe Rolim

# 1. Pacotes

library(haven)
library(dplyr)
library(survey)
library(marginaleffects)
library(car)
library(lmtest)
library(modelsummary)

# 2. Importação da base

dados <- read_dta(file.choose())

dim(dados)
names(dados)

# 3. Seleção das variáveis

base_reduzida <- select(
  dados,
  ros4,
  q10inc,
  edre,
  q2,
  q1tc_r,
  etid,
  ur,
  estratopri,
  l1n,
  wt,
  strata,
  upm
)
dim(base_reduzida)
table(base_reduzida$ros4, useNA = "always")
colSums(is.na(base_reduzida))
sum(complete.cases(select(
  base_reduzida,
  ros4, q10inc, edre, q2,
  q1tc_r, etid, ur, estratopri
)))
lapply(
  select(base_reduzida,
         ros4, q10inc, edre, q2,
         q1tc_r, etid, ur, estratopri),
  table,
  useNA = "always"
)
attr(base_reduzida$q10inc, "labels")
# 3. Transformação das variáveis
base_reduzida <- mutate(
  base_reduzida,
  renda_ordinal = as.numeric(q10inc) - 1500
)
table(base_reduzida$renda_ordinal, useNA = "always")
attr(base_reduzida$q1tc_r, "labels")
attr(base_reduzida$etid, "labels")
attr(base_reduzida$ur, "labels")
attr(base_reduzida$estratopri, "labels")
# 4. Criação das dummies
base_reduzida <- mutate(
  base_reduzida,
  mulher = case_when(
    q1tc_r == 2 ~ 1,
    q1tc_r == 1 ~ 0,
    TRUE ~ NA_real_
  ),
  nao_branco = case_when(
    etid %in% c(3, 4, 5, 1506) ~ 1,
    etid == 1 ~ 0,
    TRUE ~ NA_real_
  ),
  rural = case_when(
    ur == 2 ~ 1,
    ur == 1 ~ 0,
    TRUE ~ NA_real_
  ),
  norte_nordeste = case_when(
    estratopri %in% c(1501, 1502) ~ 1,
    estratopri %in% c(1503, 1504, 1505) ~ 0,
    TRUE ~ NA_real_
  )
)
table(base_reduzida$q1tc_r, base_reduzida$mulher, useNA = "ifany")
table(base_reduzida$etid, base_reduzida$nao_branco, useNA = "ifany")
table(base_reduzida$ur, base_reduzida$rural, useNA = "ifany")
table(base_reduzida$estratopri, base_reduzida$norte_nordeste, useNA = "ifany")
# 5. Definição da amostra principal
base_principal <- filter(
  base_reduzida,
  complete.cases(
    ros4,
    renda_ordinal,
    edre,
    q2,
    mulher,
    nao_branco,
    rural,
    norte_nordeste
  )
)
dim(base_principal)
nrow(base_principal)
# 6. Configuração do desenho amostral
desenho <- svydesign(
  ids = ~upm,
  strata = ~strata,
  weights = ~wt,
  data = base_reduzida,
  nest = TRUE
)
desenho
# 7. Seleção da amostra no desenho amostral
amostra <- subset(
  desenho,
  complete.cases(
    ros4, renda_ordinal, edre, q2,
    mulher, nao_branco, rural, norte_nordeste
  )
)
nrow(amostra$variables)
# 8. Estatísticas descritivas
svymean(
  ~ros4 + renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  design = amostra
)
# Variâncias e desvios-padrão ponderados

variancias <- svyvar(
  ~ros4 + renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  design = amostra
)

diag(as.matrix(variancias))

sqrt(diag(as.matrix(variancias)))

# Matriz de correlações ponderadas

correlacoes <- cov2cor(
  as.matrix(variancias)
)

round(correlacoes, 3)
# Apresentação da matriz de correlações

correlacoes_limpa <- correlacoes

attr(correlacoes_limpa, "var") <- NULL
attr(correlacoes_limpa, "statistic") <- NULL

round(correlacoes_limpa, 3)
# Apoio médio por gênero

svyby(~ros4, ~mulher, amostra, svymean)

# Apoio médio por raça

svyby(~ros4, ~nao_branco, amostra, svymean)

# Apoio médio por área urbana/rural

svyby(~ros4, ~rural, amostra, svymean)

# Apoio médio por Norte/Nordeste

svyby(~ros4, ~norte_nordeste, amostra, svymean)

# Renda e apoio médio por região

svyby(
  ~renda_ordinal + ros4,
  ~estratopri,
  amostra,
  svymean
)
# 9. Gráficos descritivos
dir.create("graficos", showWarnings = FALSE)
# Distribuição da ROS4
frequencias <- svytable(~ros4, design = amostra)
percentuais <- prop.table(frequencias) * 100
png("graficos/distribuicao_ros4.png", width = 1000, height = 600)

barplot(
  percentuais,
  main = "Distribuição da ROS4",
  xlab = "Nota ROS4",
  ylab = "Percentual (%)",
  col = "steelblue"
)
dev.off()

# Apoio médio por renda
por_renda <- svyby(
  ~ros4,
  ~renda_ordinal,
  design = amostra,
  FUN = svymean
)
png("graficos/apoio_por_renda.png", width = 1000, height = 600)

plot(
  por_renda$renda_ordinal,
  por_renda$ros4,
  pch = 19,
  xlab = "Faixa de renda",
  ylab = "ROS4 média"
)
dev.off()
# Apoio médio por escolaridade
por_escol <- svyby(
  ~ros4,
  ~edre,
  design = amostra,
  FUN = svymean
)

# Gráfico de apoio médio por escolaridade
png("graficos/apoio_por_escolaridade.png", 1000, 600)
plot(
  por_escol$edre,
  por_escol$ros4,
  pch = 19,
  xlab = "Escolaridade",
  ylab = "ROS4 média"
)
dev.off()
# 10. Estimação dos modelos por MQO
m1 <- svyglm(
  ros4 ~ renda_ordinal + edre,
  design = amostra
)
summary(m1)
# Modelo 2 - Renda, escolaridade e controles
m2 <- svyglm(
  ros4 ~ renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  design = amostra
)
summary(m2)
# Comparação dos coeficientes
coef(m1)
coef(m2)
# Intervalos de confiança do modelo 2
confint(m2, level = 0.95)

# Modelo 3 - Inclusão da ideologia
amostra_restrita <- subset(
  amostra,
  !is.na(l1n)
)
nrow(amostra_restrita$variables)
# Modelo 2 na amostra restrita
m2_restrito <- svyglm(
  ros4 ~ renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  design = amostra_restrita
)
summary(m2_restrito)
# Modelo 3 com ideologia
m3 <- svyglm(
  ros4 ~ renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste + l1n,
  design = amostra_restrita
)
summary(m3)
coef(m2)
coef(m2_restrito)
coef(m3)
# Modelo 4 - Escolaridade sem renda

m4 <- svyglm(
  ros4 ~ edre + q2 + mulher +
    nao_branco + rural + norte_nordeste,
  design = amostra
)

summary(m4)

# Comparação dos coeficientes de escolaridade

coef(m2)["edre"]
coef(m4)["edre"]

# Conferência do tamanho das amostras

nobs(m2)
nobs(m4)

# 11. Regressão Logit
# Criar a dummy dentro do desenho amostral
amostra <- update(
  amostra,
  apoio_max = case_when(
    ros4 == 7 ~ 1,
    ros4 %in% 1:6 ~ 0,
    TRUE ~ NA_real_
  )
)
# Conferir a distribuição ponderada
svytable(~apoio_max, design = amostra)
logit <- svyglm(
  apoio_max ~ renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  design = amostra,
  family = quasibinomial(link = "logit")
)
summary(logit)
# 12. Efeitos marginais do Logit
avg_slopes(
  logit,
  variables = c("renda_ordinal", "edre", "q2"),
  type = "response",
  newdata = amostra$variables,
  wts = "wt",
  vcov = vcov(logit)
)
avg_comparisons(
  logit,
  variables = c("mulher", "nao_branco", "rural", "norte_nordeste"),
  type = "response",
  newdata = amostra$variables,
  wts = "wt",
  vcov = vcov(logit)
)

# 13. Diagnósticos econométricos

# Regressão auxiliar ponderada.
# Os testes convencionais abaixo não incorporam
# integralmente os estratos e conglomerados.

m2_lm <- lm(
  ros4 ~ renda_ordinal + edre + q2 +
    mulher + nao_branco + rural + norte_nordeste,
  data = base_principal,
  weights = wt
)

# Correlação entre renda e escolaridade

cor(base_principal$renda_ordinal, base_principal$edre)

# Multicolinearidade

vif(m2_lm)

# Gráfico dos resíduos
png("graficos/residuos_mqo.png", width = 1000, height = 600)
plot(
  fitted(m2_lm),
  residuals(m2_lm),
  xlab = "Valores previstos",
  ylab = "Resíduos",
  pch = 19
)

abline(h = 0, col = "red")
dev.off()
# Teste de Breusch-Pagan

bptest(m2_lm)
# 14. Teste de diferença de médias por não resposta da renda

desenho_teste <- update(
  desenho,
  nao_respondeu = as.numeric(is.na(q10inc))
)

desenho_teste <- subset(
  desenho_teste,
  !is.na(ros4)
)

# Médias ponderadas dos dois grupos

svyby(
  ~ros4,
  ~nao_respondeu,
  desenho_teste,
  svymean
)

# Teste de diferença de médias

svyttest(
  ros4 ~ nao_respondeu,
  design = desenho_teste
)

# 15. Exportação da tabela de regressões

modelos <- list(
  "M1 - Básico" = m1,
  "M2 - Controles" = m2,
  "M3 - Ideologia" = m3,
  "M4 - Sem renda" = m4
)
modelsummary(
  modelos,
  coef_map = c(
    "renda_ordinal" = "Renda (faixa)",
    "edre" = "Escolaridade",
    "q2" = "Idade",
    "mulher" = "Mulher",
    "nao_branco" = "Não branco",
    "rural" = "Rural",
    "norte_nordeste" = "Norte/Nordeste",
    "l1n" = "Ideologia",
    "(Intercept)" = "Constante"
  ),
  estimate = "{estimate}{stars}",
  statistic = "({std.error})",
  stars = c("*" = 0.10, "**" = 0.05, "***" = 0.01),
  fmt = 3,
  gof_map = "nobs",
  title = "Tabela 6 – Regressões MQO: variável dependente ROS4 (1 a 7)",
  notes = "Variável dependente: ROS4 (1 a 7). Erros-padrão entre parênteses. Estimações considerando pesos, estratos e conglomerados. * p < 0,10; ** p < 0,05; *** p < 0,01.",
  output = "tabela_regressoes_formatada.docx"
)

# 16. Gráficos com intervalos de confiança de 95%

ic_renda <- confint(por_renda, level = 0.95, df = degf(amostra))
ic_escol <- confint(por_escol, level = 0.95, df = degf(amostra))

# Figura: apoio médio por renda
png("apoio_por_renda_ic95.png", width = 2000, height = 1200, res = 220)

plot(
  por_renda$renda_ordinal, por_renda$ros4,
  pch = 19, cex = 1.4, col = "steelblue4",
  xlab = "Faixa de renda familiar (1 a 15)",
  ylab = "Apoio médio à redistribuição (ROS4)",
  ylim = c(1, 7),
  xaxt = "n", bty = "l"
)
axis(1, at = 1:15)

arrows(
  por_renda$renda_ordinal, ic_renda[, 1],
  por_renda$renda_ordinal, ic_renda[, 2],
  angle = 90, code = 3, length = 0.05,
  col = "steelblue4", lwd = 1.5
)

dev.off()

# Figura: apoio médio por escolaridade
png("apoio_por_escolaridade_ic95.png", width = 2000, height = 1200, res = 220)

plot(
  por_escol$edre, por_escol$ros4,
  pch = 19, cex = 1.4, col = "steelblue4",
  xlab = "Nível de escolaridade (0 a 6)",
  ylab = "Apoio médio à redistribuição (ROS4)",
  ylim = c(1, 7),
  xaxt = "n", bty = "l"
)
axis(1, at = 0:6)

arrows(
  por_escol$edre, ic_escol[, 1],
  por_escol$edre, ic_escol[, 2],
  angle = 90, code = 3, length = 0.05,
  col = "steelblue4", lwd = 1.5
)

dev.off()