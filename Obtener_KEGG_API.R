



# ============================================================
# ANÁLISIS KEGG A PARTIR DE PROTEÍNAS .faa Y ASIGNACIONES KO
# ============================================================

# Instalar una sola vez:
 install.packages(c("BiocManager", "dplyr", "readr", "tibble"))
 BiocManager::install(c("KEGGREST", "Biostrings"))

library(KEGGREST)
library(Biostrings)
library(dplyr)
library(readr)
library(tibble)

# 1. RUTAS ----------------------------------------------------

archivo_faa <- "maxbin.002.genes.faa"
archivo_ko  <- "user_ko_definition (3).txt"
salida      <- "Maestria/Metagenomica/resultados"



dir.create(salida, recursive = TRUE, showWarnings = FALSE)

# 2. LEER PROTEÍNAS -------------------------------------------

secuencias <- readAAStringSet(archivo_faa)

proteinas <- tibble(
  # Usar como identificador el texto anterior al primer espacio
  Proteina = sub("\\s.*$", "", names(secuencias)),
  Encabezado = names(secuencias),
  Longitud_aa = width(secuencias)
)

if (nrow(proteinas) == 0L) {
  stop("El archivo .faa no contiene proteínas.")
}

if (anyDuplicated(proteinas$Proteina)) {
  stop("Hay identificadores duplicados en el archivo .faa.")
}

# 3. LEER ASIGNACIONES KO -------------------------------------
# Dos columnas, separadas por tabulaciones, sin encabezado.
# Si una proteína tiene varios KO, usar una fila por KO.

asignaciones <- read_tsv(
  archivo_ko,
  col_names = c("Proteina", "KO"),
  col_types = cols(.default = col_character()),
  show_col_types = FALSE
) |>
  mutate(
    Proteina = trimws(Proteina),
    KO = sub("^ko:", "", trimws(KO))
  ) |>
  filter(!is.na(KO), grepl("^K[0-9]{5}$", KO)) |>
  distinct(Proteina, KO)

if (nrow(asignaciones) == 0L) {
  stop("No se encontraron asignaciones KO válidas.")
}

if (any(!asignaciones$Proteina %in% proteinas$Proteina)) {
  stop("Algunos identificadores de la tabla KO no coinciden con el .faa.")
}

# 4. CONSULTAR KEGG -------------------------------------------
# Descargar tablas de referencia completas evita hacer
# una consulta independiente por cada proteína.
# Pausas para respetar el límite de solicitudes.

info_ko <- keggInfo("ko")
Sys.sleep(0.4)

nombres_ko <- keggList("ko")
Sys.sleep(0.4)

enlaces_rutas <- keggLink("pathway", "ko")
Sys.sleep(0.4)

nombres_rutas <- keggList("pathway")

# 5. ORGANIZAR REFERENCIAS ------------------------------------

tabla_ko <- tibble(
  KO = sub("^ko:", "", names(nombres_ko)),
  Funcion = unname(nombres_ko)
)

# Normalizar mapas de referencia a identificadores mapXXXXX.
# KEGG puede devolver representaciones mapXXXXX y koXXXXX
# de una misma ruta; distinct() evita contarlas dos veces.

tabla_enlaces <- tibble(
  KO = sub("^ko:", "", names(enlaces_rutas)),
  Ruta = sub(
    "^path:", "", unname(enlaces_rutas)
  )
) |>
  mutate(Ruta = sub("^ko", "map", Ruta)) |>
  distinct(KO, Ruta)

tabla_rutas <- tibble(
  Ruta = sub("^path:", "", names(nombres_rutas)),
  Nombre_ruta = unname(nombres_rutas)
)

# 6. ANOTACIÓN POR PROTEÍNA -----------------------------------

anotacion <- proteinas |>
  left_join(
    asignaciones,
    by = "Proteina",
    relationship = "one-to-many"
  ) |>
  left_join(tabla_ko, by = "KO")

# Una proteína puede estar asociada a varias rutas.
proteinas_rutas <- anotacion |>
  left_join(
    tabla_enlaces,
    by = "KO",
    relationship = "many-to-many"
  ) |>
  left_join(tabla_rutas, by = "Ruta")

# 7. RESUMIR RUTAS --------------------------------------------

resumen_rutas <- proteinas_rutas |>
  filter(!is.na(Ruta)) |>
  group_by(Ruta, Nombre_ruta) |>
  summarise(
    N_proteinas = n_distinct(Proteina),
    N_KO = n_distinct(KO),
    .groups = "drop"
  ) |>
  arrange(desc(N_proteinas))

# 8. RESUMEN GENERAL -----------------------------------------

resumen_general <- tibble(
  Total_proteinas = nrow(proteinas),
  Proteinas_con_KO = n_distinct(asignaciones$Proteina),
  KO_distintos = n_distinct(asignaciones$KO),
  Rutas_detectadas = nrow(resumen_rutas)
) |>
  mutate(
    Porcentaje_con_KO = round(
      100 * Proteinas_con_KO / Total_proteinas, 2
    )
  )

print(resumen_general)
print(head(resumen_rutas, 20))

# 9. EXPORTAR -------------------------------------------------

anotacion |> View()
proteinas_rutas |> View()
resumen_rutas |> View()


write_csv(
  anotacion,
  file.path(salida, "anotacion_proteinas_2.csv")
)

write_csv(
  proteinas_rutas,
  file.path(salida, "proteinas_rutas_2.csv")
)

write_csv(
  resumen_rutas,
  file.path(salida, "resumen_rutas_2.csv")
)

write_csv(
  resumen_general,
  file.path(salida, "resumen_general_2.csv")
)

# Guardar referencias y versión para trazabilidad
saveRDS(
  list(
    fecha_consulta = Sys.time(),
    info_ko = info_ko,
    nombres_ko = nombres_ko,
    enlaces_rutas = enlaces_rutas,
    nombres_rutas = nombres_rutas
  ),
  file.path(salida, "referencias_KEGG.rds")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(salida, "sessionInfo.txt")
)


# Graficos ----------------------------------------------------------------

top_rutas<- resumen_rutas |>
  filter(
    !Ruta %in% c("map01100", "map01110", "map01120")
  ) |>
  slice_max(
    order_by = N_proteinas,
    n = 20,
    with_ties = FALSE
  ) |>
  mutate(
    Etiqueta = paste0(Nombre_ruta, " [", Ruta, "]")
  )

g1 <- ggplot(
  top_rutas,
  aes(
    x = N_proteinas,
    y = reorder(Etiqueta, N_proteinas)
  )
) +
  geom_col(fill = "#C76B42", width = 0.75) +
  geom_text(
    aes(label = N_proteinas),
    hjust = -0.15,
    size = 3.5
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Rutas KEGG con más proteínas asociadas",
    subtitle = "Se excluyen los mapas globales 01100, 01110 y 01120",
    x = "Número de proteínas distintas",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank())

print(g1) 


ggsave(
  filename = file.path(salida, "Rutas_KEGG_proteínas_asociadas_2.png"),
  plot = g1,
  width = 13,
  height = 10,
  dpi = 300
)


# 3. LEER ASIGNACIONES DE BLASTKOALA ---------------------------

asignaciones <- read_tsv(
  archivo_ko,
  col_names = c("Proteina", "KO", "Definicion"),
  col_types = cols(.default = col_character()),
  comment = "#",
  show_col_types = FALSE
) |>
  select(Proteina, KO, Definicion) |>
  mutate(
    Proteina = trimws(Proteina),
    KO = sub("^ko:", "", trimws(KO))
  ) |>
  filter(
    !is.na(KO),
    grepl("^K[0-9]{5}$", KO)
  ) |>
  distinct(Proteina, KO, .keep_all = TRUE)

if (nrow(asignaciones) == 0L) {
  stop("No se encontraron asignaciones KO válidas. Revisa el archivo.")
}

# Identificar proteínas anotadas que no aparecen en el .faa
no_coinciden <- asignaciones |>
  anti_join(proteinas, by = "Proteina")

if (nrow(no_coinciden) > 0L) {
  print(head(no_coinciden, 10))
  
  stop(
    "Hay identificadores de BlastKOALA que no coinciden con el .faa."
  )
}

head(asignaciones)

# Contar proteínas distintas por KO
top_ko <- asignaciones |>
  filter(!is.na(KO), KO != "", !is.na(Proteina), Proteina != "") |>
  group_by(KO) |>
  summarise(
    N_proteinas = n_distinct(Proteina),
    Definicion = dplyr::first(
      Definicion[!is.na(Definicion) & trimws(Definicion) != ""],
      default = "Sin definición"
    ),
    .groups = "drop"
  ) |>
  arrange(desc(N_proteinas), KO) |>
  slice_head(n = 20) |>
  mutate(
    Etiqueta = paste0(
      KO, " — ",
      vapply(
        Definicion,
        function(x) paste(strwrap(x, width = 65), collapse = "\n"),
        character(1)
      )
    )
  )

print(top_ko, n = 20)

grafico_ko <- ggplot(
  top_ko,
  aes(
    x = N_proteinas,
    y = reorder(Etiqueta, N_proteinas)
  )
) +
  geom_col(fill = "#C76B42", width = 0.75) +
  geom_text(
    aes(label = N_proteinas),
    hjust = -0.2,
    size = 3.5
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Funciones KO con más proteínas asignadas",
    subtitle = "Anotaciones obtenidas con BlastKOALA",
    x = "Número de proteínas distintas",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 9)
  )

print(grafico_ko)

# Guardar en la carpeta de resultados definida en tu script
ggsave(
  filename = file.path(salida, "Top_20_funciones_KO_2.png"),
  plot = grafico_ko,
  width = 13,
  height = 10,
  dpi = 300
)


###############


library(dplyr)
library(ggplot2)

# 1. Relacionar los KO de interés con la función que mostrarás
funciones_kefir <- tibble::tribble(
  ~KO,      ~Gen,    ~Funcion,
  "K02810", "scrA",  "Captación de sacarosa",
  "K01621", "xfp",   "Vía de la fosfocetolasa",
  "K00016", "ldh",   "Formación de lactato",
  "K03778", "ldhA",  "Formación de lactato",
  "K00925", "ackA",  "Formación de acetato"
)


# 2. Seleccionar las proteínas del MAG que recibieron esos KO
detalle_kefir <- asignaciones |>
  select(Proteina, KO) |>
  filter(!is.na(Proteina), Proteina != "", !is.na(KO)) |>
  tidyr::separate_longer_delim(KO, delim = "/") |>
  mutate(KO = trimws(KO)) |>
  inner_join(funciones_kefir, by = "KO") |>
  distinct(Funcion, Gen, KO, Proteina)

# 3. Contar proteínas distintas por función, incluyendo categorías con cero
resumen_kefir <- funciones_kefir |>
  distinct(Funcion) |>
  left_join(
    detalle_kefir |>
      distinct(Funcion, Proteina) |>
      count(Funcion, name = "N_proteinas"),
    by = "Funcion"
  ) |>
  mutate(N_proteinas = coalesce(N_proteinas, 0L)) |>
  arrange(desc(N_proteinas))

print(resumen_kefir)

# 4. Crear el gráfico para la presentación
grafico_kefir <- ggplot(
  resumen_kefir,
  aes(x = N_proteinas, y = reorder(Funcion, N_proteinas))
) +
  geom_col(fill = "#C76B42", width = 0.6) +
  geom_text(aes(label = N_proteinas), hjust = -0.4, size = 5) +
  scale_x_continuous(
    breaks = seq.int(0, max(resumen_kefir$N_proteinas)),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Funciones asociadas con la fermentación de azúcares",
    subtitle = expression(italic("Liquorilactobacillus satsumensis") ~ "· MAG maxbin.002"),
    x = "Número de proteínas predichas en el MAG",
    y = NULL
  ) +
  theme_minimal(base_size = 15) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

print(grafico_kefir)

ggsave(
  filename = file.path(salida, "maxbin011_funciones_azucares_2.png"),
  plot = grafico_kefir,
  width = 10, height = 4.5, dpi = 300, bg = "white"
)



