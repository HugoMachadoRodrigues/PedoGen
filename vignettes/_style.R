# The look of every figure and table: vignettes, website articles and README.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

INK <- "#2B1D14"    # titles and values
SOFT <- "#6F6257"   # axes and notes
RULE <- "#E9E3DA"   # grid
# Categories, in this order (validated: colour-blind separation, chroma, contrast on white)
CAT <- c("#A8481A", "#2A78A8", "#5E8C31", "#8E5BA6", "#BF8010")
# What has an order, age above all: one hue, light to dark
EARTH <- c("#D0A050", "#B8752C", "#8A4A1C", "#4A2612")
earth <- function(n) grDevices::colorRampPalette(EARTH, space = "Lab")(n)
FONT <- local({
  if (!all(vapply(c("systemfonts", "ragg"), requireNamespace, NA, quietly = TRUE))) return("sans")
  f <- as.data.frame(systemfonts::system_fonts())
  f <- f[f$family == "Avenir Next", ]
  pick <- function(name) as.list(f[f$name == name, c("path", "index")])
  if (!nrow(f)) return("sans")
  systemfonts::register_font("Pedo Sans", plain = pick("AvenirNext-Medium"), bold = pick("AvenirNext-DemiBold"),
                             italic = pick("AvenirNext-MediumItalic"), bolditalic = pick("AvenirNext-DemiBoldItalic"))
  "Pedo Sans"
})

theme_pedo <- function(size = 12) {
  theme_minimal(base_size = size, base_family = FONT) +
    theme(
      text = element_text(colour = INK),
      plot.title = element_text(face = "bold", size = ggplot2::rel(1.15), margin = margin(b = 3)),
      plot.subtitle = element_text(colour = SOFT, size = ggplot2::rel(0.95), lineheight = 1.15, margin = margin(b = 10)),
      plot.title.position = "plot", plot.caption = element_text(colour = SOFT, size = ggplot2::rel(0.78), hjust = 0),
      axis.title = element_text(colour = SOFT, size = ggplot2::rel(0.9)), axis.text = element_text(colour = SOFT, size = ggplot2::rel(0.85)),
      panel.grid.major = element_line(colour = RULE, linewidth = 0.35), panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", hjust = 0, size = ggplot2::rel(0.95), colour = INK),
      legend.position = "top", legend.justification = "left", legend.title = element_text(colour = SOFT, size = ggplot2::rel(0.9)),
      legend.text = element_text(size = ggplot2::rel(0.88)), legend.key.width = grid::unit(20, "pt"), legend.margin = margin(0, 0, 2, 0),
      panel.spacing = grid::unit(16, "pt"), plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(10, 20, 8, 10))
}
theme_set(theme_pedo())
update_geom_defaults("line", list(linewidth = 0.9))
update_geom_defaults("path", list(linewidth = 0.9))
for (g in c("text", "label")) update_geom_defaults(g, list(family = FONT, colour = INK, size = 3.4))

depth_axis <- function(...) scale_y_reverse(name = "Depth (cm)", expand = expansion(mult = c(0.02, 0.02)), ...)
# Light to dark, for a quantity on a map or a matrix
scale_fill_soil <- function(...) scale_fill_gradientn(colours = c("#FBF6EC", EARTH), na.value = "white", ...)
# The same for a quantity with a sign: blue below zero, grey at zero, brown above
scale_fill_sign <- function(...) scale_fill_gradient2(low = CAT[2], mid = "#F0EDE8", high = CAT[1], midpoint = 0, ...)
# A matrix as a picture: rows down, columns across, both by depth in cm
matrix_plot <- function(M, z, xlab = "To the layer at (cm)", ylab = "From the layer at (cm)") {
  d <- data.frame(row = z[row(M)], col = z[col(M)], v = as.vector(M))
  ggplot(d, aes(col, row, fill = v)) + geom_raster() + coord_equal(expand = FALSE) + scale_y_reverse() +
    labs(x = xlab, y = ylab) + theme(panel.grid = element_blank())
}
kyr <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else if (v >= 1e6) paste(format(v / 1e6), "Myr") else if (v >= 1e3) paste(format(v / 1e3), "kyr") else paste(v, "yr"), "", USE.NAMES = FALSE)
num <- function(x) torch::as_array(x$detach()$cpu())

# Tables: a short caption, right-aligned numbers, the style in pkgdown/extra.css
tab <- function(x, caption, digits = 2, align = NULL, names = NULL, ...) {
  if (is.null(align)) align <- ifelse(vapply(x, is.numeric, NA), "r", "l")
  if (!is.null(names)) names(x) <- names
  # a unit in parentheses stays on one line
  names(x) <- base::sub("(\\([^()$]*\\))$", '<span class="unit">\\1</span>', names(x))
  knitr::kable(x, "html", caption = caption, digits = digits, align = align, row.names = FALSE, escape = FALSE,
               table.attr = 'class="table pedo"', ...)
}
# The result of a numerical check: a relative difference, or "exact"
rel <- function(a, b) {
  e <- max(abs(a / b - 1), na.rm = TRUE)
  if (e == 0) "exact" else formatC(e, format = "e", digits = 1)
}
# checks("What was compared" = "result", ...)
checks <- function(..., caption = "Numerical checks.") {
  x <- c(...)
  tab(data.frame(names(x), unname(x)), caption, names = c("Check", "Result"), align = c("l", "r"))
}
# The symbols of an equation: symbols("$k_w$ | rate at 10 °C | yr⁻¹ | 1e-5", ...)
symbols_table <- function(..., caption = "Symbols.") {
  m <- do.call(rbind, lapply(strsplit(c(...), " | ", fixed = TRUE), function(v) v[1:4]))
  tab(data.frame(Symbol = m[, 1], Meaning = m[, 2], Unit = m[, 3], Default = m[, 4]), caption)
}

if (requireNamespace("knitr", quietly = TRUE)) {
  knitr::opts_chunk$set(collapse = TRUE, comment = "#>", dev = if (FONT == "sans") "png" else "ragg_png",
                        dpi = if (identical(Sys.getenv("IN_PKGDOWN"), "true")) 192 else 100,
                        fig.width = 9, fig.height = 4.6, out.width = "100%", fig.align = "center",
                        message = FALSE, warning = FALSE)
}

# References, each checked against its DOI record: refs("white1995", "opolot2015")
refs <- function(...) {
  d <- read.delim(textConnection(REFS), sep = "|", header = FALSE, strip.white = TRUE, quote = "", col.names = c("key", "text", "doi"))
  k <- c(...)
  stopifnot(k %in% d$key)
  d <- d[d$key %in% k, ]
  d <- d[order(d$text), ]
  url <- vapply(d$doi, utils::URLencode, "", reserved = TRUE)
  knitr::asis_output(paste0("- ", d$text, ifelse(nzchar(d$doi), sprintf(" <a href=\"https://doi.org/%s\">doi</a>", url), ""), collapse = "\n"))
}
REFS <- "cao2024 | Cao F, Li W, Jiang Y, Gan X, Zhao C, Ma J (2024). Effects of grazing on grassland biomass and biodiversity: a global synthesis. *Field Crops Research* 306, 109204. | 10.1016/j.fcr.2023.109204
abdalla2016 | Abdalla K, Chivenge P, Ciais P, Chaplot V (2016). No-tillage lessens soil CO2 emissions the most under arid and sandy soil conditions: results from a meta-analysis. *Biogeosciences* 13, 3619–3633. | 10.5194/bg-13-3619-2016
betancur2024 | Betancur-Corredor B, Zaitsev A, Russell DJ (2024). The impact of multiple agricultural land uses in sustaining earthworm communities in agroecosystems: a global meta-analysis. *Scientific Reports* 14, 30160. | 10.1038/s41598-024-81676-5
jacobs2020 | Jacobs A, Poeplau C, Weiser C, Fahrion-Nitschke A, Don A (2020). Exports and inputs of organic carbon on agricultural soils in Germany. *Nutrient Cycling in Agroecosystems* 118, 249–271. | 10.1007/s10705-020-10087-5
tan2002 | Tan CS, Drury CF, Reynolds WD, Groenevelt PH, Dadfar H (2002). Water and nitrate loss through tiles under a clay loam soil in Ontario after 42 years of consistent fertilization and crop rotation. *Agriculture, Ecosystems & Environment* 93, 121–130. | 10.1016/S0167-8809(01)00359-0
bellman1961 | Bellman R (1961). On the approximation of curves by line segments using dynamic programming. *Communications of the ACM* 4, 284. | 10.1145/366573.366611
fisher1958 | Fisher WD (1958). On grouping for maximum homogeneity. *Journal of the American Statistical Association* 53, 789–798. | 10.1080/01621459.1958.10501479
soilkey2026 | Rodrigues H (2026). *soilKey: Automated soil profile classification per WRB 2022, SiBCS 5, and USDA Soil Taxonomy 13*. R package. |
tarantola2005 | Tarantola A (2005). *Inverse Problem Theory and Methods for Model Parameter Estimation*. SIAM, Philadelphia. | 10.1137/1.9780898717921
golub1969 | Golub GH, Welsch JH (1969). Calculation of Gauss quadrature rules. *Mathematics of Computation* 23, 221–230. | 10.1090/S0025-5718-69-99647-1
leveque2002 | LeVeque RJ (2002). *Finite Volume Methods for Hyperbolic Problems*. Cambridge University Press. | 10.1017/CBO9780511791253
strang1968 | Strang G (1968). On the construction and comparison of difference schemes. *SIAM Journal on Numerical Analysis* 5, 506–517. | 10.1137/0705041
schaetzl1994 | Schaetzl RJ, Barrett LR, Winkler JA (1994). Choosing models for soil chronofunctions and fitting them to data. *European Journal of Soil Science* 45, 219–232. | 10.1111/j.1365-2389.1994.tb00503.x
stone1974 | Stone M (1974). Cross-validatory choice and assessment of statistical predictions. *Journal of the Royal Statistical Society B* 36, 111–133. | 10.1111/j.2517-6161.1974.tb00994.x
tierney1986 | Tierney L, Kadane JB (1986). Accurate approximations for posterior moments and marginal densities. *Journal of the American Statistical Association* 81, 82–86. | 10.1080/01621459.1986.10478240
davies1938 | Davies CW (1938). The extent of dissociation of salts in water. Part VIII. An equation for the mean ionic activity coefficient of an electrolyte in water, and a revision of the dissociation constants of some sulphates. *Journal of the Chemical Society*, 2093–2098. | 10.1039/jr9380002093
helling1964 | Helling CS, Chesters G, Corey RB (1964). Contribution of organic matter and clay to soil cation-exchange capacity as affected by the pH of the saturating solution. *Soil Science Society of America Journal* 28, 517–520. | 10.2136/sssaj1964.03615995002800040020x
lamb2000 | Lamb D, Bowersox V (2000). The national atmospheric deposition program: an overview. *Atmospheric Environment* 34, 1661–1663. | 10.1016/S1352-2310(99)00425-2
magdoff1985 | Magdoff FR, Bartlett RJ (1985). Soil pH buffering revisited. *Soil Science Society of America Journal* 49, 145–148. | 10.2136/sssaj1985.03615995004900010029x
ponnamperuma1972 | Ponnamperuma FN (1972). The chemistry of submerged soils. *Advances in Agronomy* 24, 29–96. | 10.1016/S0065-2113(08)60633-1
soilsurveymanual2017 | Soil Science Division Staff (2017). *Soil Survey Manual*. USDA Handbook 18. Government Printing Office, Washington, DC. |
vepraskas2012 | Vepraskas MJ, Lindbo DL (2012). Redoximorphic features as related to soil hydrology and hydric soils. In *Hydropedology*, 143–172. | 10.1016/B978-0-12-386941-8.00005-8
abdalla2013 | Abdalla M, Osborne B, Lanigan G, et al. (2013). Conservation tillage systems: a review of its consequences for greenhouse gas emissions. *Soil Use and Management* 29, 199–209. | 10.1111/sum.12030
beillouin2023 | Beillouin D, Corbeels M, Demenois J, et al. (2023). A global meta-analysis of soil organic carbon in the Anthropocene. *Nature Communications* 14. | 10.1038/s41467-023-39338-z
bolinder2007 | Bolinder MA, Janzen HH, Gregorich EG, Angers DA, VandenBygaart AJ (2007). An approach for estimating net primary productivity and annual carbon inputs to soil for common agricultural crops in Canada. *Agriculture, Ecosystems & Environment* 118, 29–42. | 10.1016/j.agee.2006.05.013
briones2017 | Briones MJI, Schmidt O (2017). Conventional tillage decreases the abundance and biomass of earthworms and alters their community structure in a global meta-analysis. *Global Change Biology* 23, 4396–4419. | 10.1111/gcb.13744
farley2005 | Farley KA, Jobbágy EG, Jackson RB (2005). Effects of afforestation on water yield: a global synthesis with implications for policy. *Global Change Biology* 11, 1565–1576. | 10.1111/j.1365-2486.2005.01011.x
guo2002 | Guo LB, Gifford RM (2002). Soil carbon stocks and land use change: a meta analysis. *Global Change Biology* 8, 345–360. | 10.1046/j.1354-1013.2002.00486.x
mckay1979 | McKay MD, Beckman RJ, Conover WJ (1979). A comparison of three methods for selecting values of input variables in the analysis of output from a computer code. *Technometrics* 21, 239–245. | 10.2307/1268522
vanleer1977 | Van Leer B (1977). Towards the ultimate conservative difference scheme. IV. A new approach to numerical convection. *Journal of Computational Physics* 23, 276–299. | 10.1016/0021-9991(77)90095-X
wei2014 | Wei X, Shao M, Gale W, Li L (2014). Global pattern of soil carbon losses due to the conversion of forests to agricultural land. *Scientific Reports* 4, 4062. | 10.1038/srep04062
zhou2014 | Zhou M, Butterbach-Bahl K (2014). Assessment of nitrate leaching loss on a yield-scaled basis from maize and wheat cropping systems. *Plant and Soil* 374, 977–991. | 10.1007/s11104-013-1876-9
andren1997 | Andrén O, Kätterer T (1997). ICBM: the introductory carbon balance model for exploration of soil carbon balances. *Ecological Applications* 7, 1226–1236. | 10.1890/1051-0761(1997)007[1226:ITICBM]2.0.CO;2
arkley1963 | Arkley RJ (1963). Calculation of carbonate and water movement in soil from climatic data. *Soil Science* 96, 239–248. | 10.1097/00010694-196310000-00003
astete2015 | Astete CE, Constant WD, Thibodeaux LJ, Seals RK, Selim HM (2015). Bioturbation-driven particle transport in surface soil. *Soil Science* 180, 2–9. | 10.1097/SS.0000000000000109
baisden2002 | Baisden WT, Amundson R, Brenner DL, et al. (2002). A multiisotope C and N modeling analysis of soil organic matter turnover and transport as a function of soil depth in a California annual grassland soil chronosequence. *Global Biogeochemical Cycles* 16(4). | 10.1029/2001GB001823
baydin2018 | Baydin AG, Pearlmutter BA, Radul AA, Siskind JM (2015). Automatic differentiation in machine learning: a survey. *arXiv*. | 10.48550/arXiv.1502.05767
beaudette2013 | Beaudette DE, Roudier P, O'Geen AT (2013). Algorithms for quantitative pedology: a toolkit for soil scientists. *Computers & Geosciences* 52, 258–268. | 10.1016/j.cageo.2012.10.020
beven1979 | Beven KJ, Kirkby MJ (1979). A physically based, variable contributing area model of basin hydrology. *Hydrological Sciences Bulletin* 24, 43–69. | 10.1080/02626667909491834
bishop1999 | Bishop TFA, McBratney AB, Laslett GM (1999). Modelling soil attribute depth functions with equal-area quadratic smoothing splines. *Geoderma* 91, 27–45. | 10.1016/S0016-7061(99)00003-8
brimhall1987 | Brimhall GH, Dietrich WE (1987). Constitutive mass balance relations between chemical composition, volume, density, porosity, and strain in metasomatic hydrochemical systems. *Geochimica et Cosmochimica Acta* 51, 567–587. | 10.1016/0016-7037(87)90070-6
brook1983 | Brook GA, Folkoff ME, Box EO (1983). A world model of soil carbon dioxide. *Earth Surface Processes and Landforms* 8, 79–88. | 10.1002/esp.3290080108
brun2001 | Brun R, Reichert P, Künsch HR (2001). Practical identifiability analysis of large environmental simulation models. *Water Resources Research* 37, 1015–1030. | 10.1029/2000WR900350
cerling1984 | Cerling TE (1984). The stable isotopic composition of modern soil carbonate and its relationship to climate. *Earth and Planetary Science Letters* 71, 229–240. | 10.1016/0012-821X(84)90089-X
cotrufo2013 | Cotrufo MF, Wallenstein MD, Boot CM, Denef K, Paul E (2013). The Microbial Efficiency-Matrix Stabilization (MEMS) framework. *Global Change Biology* 19, 988–995. | 10.1111/gcb.12113
cotrufo2019 | Cotrufo MF, Ranalli MG, Haddix ML, Six J, Lugato E (2019). Soil carbon storage informed by particulate and mineral-associated organic matter. *Nature Geoscience* 12, 989–994. | 10.1038/s41561-019-0484-6
don2011 | Don A, Schumacher J, Freibauer A (2011). Impact of tropical land-use change on soil organic carbon stocks: a meta-analysis. *Global Change Biology* 17, 1658–1670. | 10.1111/j.1365-2486.2010.02336.x
elzein1995 | Elzein A, Balesdent J (1995). Mechanistic simulation of vertical distribution of carbon concentrations and residence times in soils. *Soil Science Society of America Journal* 59, 1328–1335. | 10.2136/sssaj1995.03615995005900050019x
finke2008 | Finke PA, Hutson JL (2008). Modelling soil genesis in calcareous loess. *Geoderma* 145, 462–479. | 10.1016/j.geoderma.2008.01.017
gardner1958 | Gardner WR (1958). Some steady-state solutions of the unsaturated moisture flow equation with application to evaporation from a water table. *Soil Science* 85, 228–232. | 10.1097/00010694-195804000-00006
govers1994 | Govers G, Vandaele K, Desmet P, Poesen J, Bunte K (1994). The role of tillage in soil redistribution on hillslopes. *European Journal of Soil Science* 45, 469–478. | 10.1111/j.1365-2389.1994.tb00532.x
graven2017 | Graven H, Allison CE, Etheridge DM, et al. (2017). Compiled records of carbon isotopes in atmospheric CO₂ for historical simulations in CMIP6. *Geoscientific Model Development* 10, 4405–4417. | 10.5194/gmd-10-4405-2017
hanson2000 | Hanson PJ, Edwards NT, Garten CT, Andrews JA (2000). Separating root and soil microbial contributions to soil respiration. *Biogeochemistry* 48, 115–146. | 10.1023/A:1006244819642
harden1982 | Harden JW (1982). A quantitative index of soil development from field descriptions: examples from a chronosequence in central California. *Geoderma* 28, 1–28. | 10.1016/0016-7061(82)90037-4
hassink1997 | Hassink J (1997). The capacity of soils to preserve organic C and N by their association with clay and silt particles. *Plant and Soil* 191, 77–87. | 10.1023/A:1004213929699
hoosbeek1992 | Hoosbeek MR, Bryant RB (1992). Towards the quantitative modeling of pedogenesis: a review. *Geoderma* 55, 183–210. | 10.1016/0016-7061(92)90083-J
hua2022 | Hua Q, Turnbull JC, Santos GM, et al. (2022). Atmospheric radiocarbon for the period 1950–2019. *Radiocarbon* 64, 723–745. | 10.1017/RDC.2021.95
huggett1998 | Huggett RJ (1998). Soil chronosequences, soil development, and soil evolution: a critical review. *Catena* 32, 155–172. | 10.1016/S0341-8162(98)00053-8
jackson1996 | Jackson RB, Canadell J, Ehleringer JR, Mooney HA, Sala OE, Schulze ED (1996). A global analysis of root distributions for terrestrial biomes. *Oecologia* 108, 389–411. | 10.1007/BF00333714
jagercikova2014 | Jagercikova M, Cornu S, Le Bas C, Evrard O (2015). Vertical distributions of ¹³⁷Cs in soils: a meta-analysis. *Journal of Soils and Sediments* 15, 81–95. | 10.1007/s11368-014-0982-5
jenny1941 | Jenny H (1941). *Factors of Soil Formation: A System of Quantitative Pedology*. McGraw-Hill, New York. |
jobbagy2001 | Jobbágy EG, Jackson RB (2001). The distribution of soil nutrients with depth: global patterns and the imprint of plants. *Biogeochemistry* 53, 51–77. | 10.1023/A:1010760720215
johnson1987 | Johnson DL, Watson-Stegner D, Johnson DN, Schaetzl RJ (1987). Proisotropic and proanisotropic processes of pedoturbation. *Soil Science* 143, 278–292. | 10.1097/00010694-198704000-00005
kaiser2012 | Kaiser K, Kalbitz K (2012). Cycling downwards: dissolved organic matter in soils. *Soil Biology and Biochemistry* 52, 29–32. | 10.1016/j.soilbio.2012.04.002
kalbitz2000 | Kalbitz K, Solinger S, Park JH, Michalzik B, Matzner E (2000). Controls on the dynamics of dissolved organic matter in soils: a review. *Soil Science* 165, 277–304. | 10.1097/00010694-200004000-00001
kingma2014 | Kingma DP, Ba J (2014). Adam: a method for stochastic optimization. *arXiv*. | 10.48550/arXiv.1412.6980
koven2013 | Koven CD, Riley WJ, Subin ZM, et al. (2013). The effect of vertically resolved soil biogeochemistry and alternate soil C and N models on C dynamics of CLM4. *Biogeosciences* 10, 7109–7131. | 10.5194/bg-10-7109-2013
lawrence2020 | Lawrence CR, Beem-Miller J, Hoyt AM, et al. (2020). An open-source database for the synthesis of soil radiocarbon data: ISRaD version 1.0. *Earth System Science Data* 12, 61–76. | 10.5194/essd-12-61-2020
masiello2004 | Masiello CA, Chadwick OA, Southon J, Torn MS, Harden JW (2004). Weathering controls on mechanisms of carbon storage in grassland soils. *Global Biogeochemical Cycles* 18(4). | 10.1029/2004GB002219
michalzik2001 | Michalzik B, Kalbitz K, Park JH, Solinger S, Matzner E (2001). Fluxes and concentrations of dissolved organic carbon and nitrogen: a synthesis for temperate forests. *Biogeochemistry* 52, 173–205. | 10.1023/A:1006441620810
milne1935 | Milne G (1935). Some suggested units of classification and mapping, particularly for East African soils. *Soil Research* 4, 183–198. |
minasny2015 | Minasny B, Finke P, Stockmann U, Vanwalleghem T, McBratney AB (2015). Resolving the integral connection between pedogenesis and landscape evolution. *Earth-Science Reviews* 150, 102–120. | 10.1016/j.earscirev.2015.07.004
montgomery2007 | Montgomery DR (2007). Soil erosion and agricultural sustainability. *PNAS* 104, 13268–13272. | 10.1073/pnas.0611508104
morris1991 | Morris MD (1991). Factorial sampling plans for preliminary computational experiments. *Technometrics* 33, 161–174. | 10.1080/00401706.1991.10484804
opolot2015 | Opolot E, Yu YY, Finke PA (2015). Modeling soil genesis at pedon and landscape scales: achievements and problems. *Quaternary International* 376, 34–46. | 10.1016/j.quaint.2014.02.017
parton1987 | Parton WJ, Schimel DS, Cole CV, Ojima DS (1987). Analysis of factors controlling soil organic matter levels in Great Plains grasslands. *Soil Science Society of America Journal* 51, 1173–1179. | 10.2136/sssaj1987.03615995005100050015x
plummer1982 | Plummer LN, Busenberg E (1982). The solubilities of calcite, aragonite and vaterite in CO₂-H₂O solutions between 0 and 90 °C. *Geochimica et Cosmochimica Acta* 46, 1011–1040. | 10.1016/0016-7037(82)90056-4
poeplau2011 | Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of soil organic carbon after land-use change in the temperate zone. *Global Change Biology* 17, 2415–2427. | 10.1111/j.1365-2486.2011.02408.x
reuss1983 | Reuss JO (1983). Implications of the calcium-aluminum exchange system for the effect of acid precipitation on soils. *Journal of Environmental Quality* 12, 591–595. | 10.2134/jeq1983.00472425001200040032x
roering1999 | Roering JJ, Kirchner JW, Dietrich WE (1999). Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. *Water Resources Research* 35, 853–870. | 10.1029/1998WR900090
rogness2024 | Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of U.S. Geological Survey Bulletin 1590, collected across the Western United States between 1975 and 1983. *U.S. Geological Survey data release*. | 10.5066/P1LNNTHH
rumpel2011 | Rumpel C, Kögel-Knabner I (2011). Deep soil organic matter: a key but poorly understood component of terrestrial C cycle. *Plant and Soil* 338, 143–158. | 10.1007/s11104-010-0391-5
schwertmann1985 | Schwertmann U (1985). The effect of pedogenic environments on iron oxide minerals. *Advances in Soil Science* 1, 171–200. | 10.1007/978-1-4612-5046-3_5
shen2023 | Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling to unify machine learning and physical models for geosciences. *Nature Reviews Earth & Environment* 4, 552–567. | 10.1038/s43017-023-00450-9
sibcs2018 | Santos HG, Jacomine PKT, Anjos LHC, et al. (2018). *Sistema Brasileiro de Classificação de Solos*, 5th ed. Embrapa, Brasília. |
sierra2018 | Sierra CA (2018). Forecasting atmospheric radiocarbon decline to pre-bomb values. *Radiocarbon* 60, 1055–1066. | 10.1017/RDC.2018.33
stieglitz1997 | Stieglitz M, Rind D, Famiglietti J, Rosenzweig C (1997). An efficient approach to modeling the topographic control of surface hydrology for regional and global climate modeling. *Journal of Climate* 10, 118–137. | 10.1175/1520-0442(1997)010<0118:AEATMT>2.0.CO;2
stuiver1977 | Stuiver M, Polach HA (1977). Discussion: reporting of ¹⁴C data. *Radiocarbon* 19, 355–363. | 10.1017/S0033822200003672
taxonomy2014 | Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA Natural Resources Conservation Service, Washington, DC. |
torn1997 | Torn MS, Trumbore SE, Chadwick OA, Vitousek PM, Hendricks DM (1997). Mineral control of soil organic carbon storage and turnover. *Nature* 389, 170–173. | 10.1038/38260
torrent1983 | Torrent J, Schwertmann U, Fechter H, Alférez F (1983). Quantitative relationships between soil color and hematite content. *Soil Science* 136, 354–358. | 10.1097/00010694-198312000-00004
trumbore2000 | Trumbore S (2000). Age of soil organic matter and soil respiration: radiocarbon constraints on belowground C dynamics. *Ecological Applications* 10, 399–411. | 10.1890/1051-0761(2000)010[0399:AOSOMA]2.0.CO;2
tsai2021 | Tsai WP, Feng D, Pan M, et al. (2021). From calibration to parameter learning: harnessing the scaling effects of big data in geoscientific modeling. *Nature Communications* 12, 5988. | 10.1038/s41467-021-26107-z
turc1954 | Turc L (1954). Le bilan d'eau des sols: relations entre les précipitations, l'évaporation et l'écoulement. *Annales Agronomiques* 5, 491–596. |
vanbreemen1983 | van Breemen N, Mulder J, Driscoll CT (1983). Acidification and alkalinization of soils. *Plant and Soil* 75, 283–308. | 10.1007/BF02369968
white1995 | White AF, Blum AE (1995). Effects of climate on chemical weathering in watersheds. *Geochimica et Cosmochimica Acta* 59, 1729–1747. | 10.1016/0016-7037(95)00078-E
white1999 | White AF, Blum AE, Bullen TD, et al. (1999). The effect of temperature on experimental and natural chemical weathering rates of granitoid rocks. *Geochimica et Cosmochimica Acta* 63, 3277–3291. | 10.1016/S0016-7037(99)00250-1
wrb2022 | IUSS Working Group WRB (2022). *World Reference Base for Soil Resources*, 4th ed. International Union of Soil Sciences, Vienna. |
zhang2001 | Zhang L, Dawes WR, Walker GR (2001). Response of mean annual evapotranspiration to vegetation changes at catchment scale. *Water Resources Research* 37, 701–708. | 10.1029/2000WR900325"
