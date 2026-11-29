donnees <- read.csv2("donnees.csv")
donnees$Concentration <- factor(donnees$Concentration,
                                levels = unique(donnees$Concentration))
str(donnees)  

resume <- aggregate(IAM ~ Conc_gL, data = donnees,
                    FUN = function(x) c(Moyenne = mean(x),
                                        SD = sd(x),
                                        n = length(x)))
resume <- do.call(data.frame, resume)
names(resume) <- c("Conc_gL", "Moyenne", "SD", "n")
resume$SEM <- resume$SD / sqrt(resume$n)
print(resume, digits = 3)


kw <- kruskal.test(IAM ~ Concentration, data = donnees)
print(kw) #p-value = 0.08212>0.05 le test est non significatif
#on ne rejette pas H0 : les 7 conditions de concentration en acide acétique ont la même distribution d'IAM
#mais forte variabilité à prendre en compte !! test non paramétrique peu puissant

#Le Kruskal-Wallis ignore l'ordre des concentrations : il traite 0,001 et 0,01 g/L comme des groupes sans lien entre eux.
#Spearman
#Le Jonckheere-Terpstra utilise cet ordre, donc il est plus puissant pour détecter une corrélation dose-réponse

#test de corrélation de Spearman entre le gradient de concentration et l'IAM
#H0 : il n'y a pas de lien entre l gradient de concentration et l'IAM

sp <- cor.test(donnees$Conc_gL, donnees$IAM, method = "spearman", exact = FALSE)
print(sp)
#data:  donnees$Conc_gL and donnees$IAM
#S = 3495, p-value = 0.001728 <0.05 test significatif : il y a un lien entre gradient de concentration et IAM
#alternative hypothesis: true rho is not equal to 0
#sample estimates:
 # rho (force de corrélation) :
#0.5105042 

#test de Jonckheere-Terpstra pour savoir si l'IAM augmnte avc le gradient (compte les paires dans le bon sens)
#test qui corrige les ex aeqo
#H0 : l'IAM n'augmente pas avec l gradient de concentration
jt_test <- function(y, g) { 
  g <- factor(g, levels = unique(g))
  groupes <- split(y, g)
  k <- length(groupes)
  J <- 0
  for (i in 1:(k - 1)) for (j in (i + 1):k) {
    for (a in groupes[[i]]) {
      J <- J + sum(groupes[[j]] > a) + 0.5 * sum(groupes[[j]] == a)
    }
  }
  n <- sapply(groupes, length); N <- sum(n)
  t <- as.numeric(table(y))
  E <- (N^2 - sum(n^2)) / 4
  V <- (N*(N-1)*(2*N+5) - sum(n*(n-1)*(2*n+5)) - sum(t*(t-1)*(2*t+5))) / 72 +
       sum(n*(n-1)*(n-2)) * sum(t*(t-1)*(t-2)) / (36*N*(N-1)*(N-2)) +
       sum(n*(n-1)) * sum(t*(t-1)) / (8*N*(N-1))
  z <- (J - E) / sqrt(V)
  p <- pnorm(z, lower.tail = FALSE)
  cat("Jonckheere-Terpstra (R de base) : J =", J, "; z =", round(z, 2),
      "; p (unilatéral) =", signif(p, 3), "\n")
  p
}

if (requireNamespace("DescTools", quietly = TRUE)) {
  jt <- DescTools::JonckheereTerpstraTest(IAM ~ Concentration, data = donnees,
                                          alternative = "increasing")
  print(jt)
  p_jt <- jt$p.value
} else {
  p_jt <- jt_test(donnees$IAM, donnees$Concentration)
}

#data:  IAM by Concentration
#JT = 360.5, p-value = 0.002425<0.05 test significatif
#alternative hypothesis: increasing
#On rejette H0 : il y a un lien entre le gradient de concentration croissant en acide acétique et l'indice IAM
#l'IAM augmente avec la concentration

#peut-on avoir les NOECet LOEC ?
# Test de Jonckheere-Terpstra séquentiel (step-down) 
step_down <- function(y, g) {
  g <- factor(g, levels = unique(g))
  niv <- levels(g)
  for (m in length(niv):2) {
    garder <- g %in% niv[1:m]
    cat("Témoin à", niv[m], "g/L -> ")
    p <- jt_test(y[garder], droplevels(g[garder]))
    if (p >= 0.05) {
      cat("\nArrêt : NOEC =", niv[m], "g/L ; LOEC =", niv[m + 1], "g/L\n")
      return(invisible(NULL))
    }
  }
  cat("\nToutes les concentrations diffèrent du témoin : LOEC =", niv[2], "g/L, pas de NOEC\n")
}

step_down(donnees$IAM, donnees$Concentration)


#LOEC de 0,004 g/L et une NOEC de 0,002 g/L


virgule <- function(x, d = 3) format(round(x, d), nsmall = d, decimal.mark = ",") #afficher avec 3 décimales 

trace_dose_reponse <- function() {
  par(mar = c(4.5, 4.5, 1, 1))
  plot(resume$Conc_gL, resume$Moyenne, type = "n",
       xlim = c(-0.0003, 0.0103), ylim = c(0, 105), las = 1, xaxt = "n",
       xlab = "Concentration en acide acétique (g/L)",
       ylab = "IAM (moyenne ± SEM)")
  axis(1, at = resume$Conc_gL,
       labels = format(resume$Conc_gL, decimal.mark = ",", scientific = FALSE,
                       drop0trailing = TRUE))
  # Valeurs individuelles (une hydre = un point)
  points(jitter(donnees$Conc_gL, amount = 0.00012), donnees$IAM,
         pch = 16, col = adjustcolor("grey50", alpha.f = 0.45))
 
  # Barres d'erreur (SEM), sauf quand SEM = 0 (témoin)
  a <- resume$SEM > 0
  arrows(resume$Conc_gL[a], resume$Moyenne[a] - resume$SEM[a],
         resume$Conc_gL[a], resume$Moyenne[a] + resume$SEM[a],
         angle = 90, code = 3, length = 0.04, lwd = 1.5)
  points(resume$Conc_gL, resume$Moyenne, pch = 21, bg = "black", cex = 1.3)
  # Résultats des tests
  legend("topleft", bty = "n", cex = 0.85,
         legend = c(paste0("Spearman : rho = ", virgule(sp$estimate, 2),
                           " ; p = ", virgule(sp$p.value)),
                    paste0("Jonckheere-Terpstra : p = ", virgule(p_jt))))
}

trace_dose_reponse()                                   


# p-value de chaque concentration vs témoin (Jonckheere-Terpstra séquentiel)
niv <- levels(donnees$Concentration)
p_sd <- rep(NA, length(niv) - 1); names(p_sd) <- niv[-1]
for (m in length(niv):2) {
  garder <- donnees$Concentration %in% niv[1:m]
  p_sd[niv[m]] <- jt_test(donnees$IAM[garder], droplevels(donnees$Concentration[garder]))
  if (p_sd[niv[m]] >= 0.05) break
}
e <- etoiles(p_sd); e[is.na(e)] <- ""


# Astérisques : * p < 0,05 ; ** p < 0,01 ; *** p < 0,001
etoiles <- function(p) ifelse(p < 0.001, "***",
                              ifelse(p < 0.01, "**",
                                     ifelse(p < 0.05, "*", "")))
# Boxplot avec les astérisques
trace_boxplot <- function() {
  par(mar = c(4.5, 4.5, 1, 1))
  boxplot(IAM ~ Concentration, data = donnees, las = 1, yaxt = "n",
          names = c("Témoin", niv[-1]),
          xlab = "Concentration en acide acétique (g.L-1)",
          ylab = "IAM", ylim = c(0, 110), col = "grey90")
  axis(2, at = seq(0, 100, 25), las = 1)
  stripchart(IAM ~ Concentration, data = donnees,
             vertical = TRUE, method = "jitter",
             pch = 16, col = "grey30", add = TRUE)
  text(2:length(niv), 107, e, cex = 1.3)
}

trace_boxplot()

citation()

