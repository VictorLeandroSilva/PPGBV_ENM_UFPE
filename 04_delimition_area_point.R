# Carregar pacotes necessários
library(sf)
library(dplyr)

# dir geral
pacth_01 = "E:/Modelagem_doutorado/Occ_ModelPronto"
setwd(pacth_01)
dir()

li <- dir(pattern = ".csv")

###---------------------------------------------------------------------------------------###

## limite (shape)
# directory
pacth_02 = "C:/Users/Pichau/OneDrive/Shapes/america do sul"
setwd(pacth_02)

# import limit
lim <- sf::st_read("samer.shp")
lim <- st_set_crs(lim, 4326)
crs1 <- st_crs(lim)
###---------------------------------------------------------------------------------------###

i <- 1
while (i < 452) {
setwd("E:/Modelagem_doutorado/Occ_ModelPronto")
# Carregar os dados de pontos de distribuição de espécies
# Supondo que você tenha um arquivo shapefile chamado "pontos.shp"
sp <- read.csv(li[i])
tx <- unlist(stringr::str_split(li[i],'.csv'))
tx <- unique(tx[[1]])

geometry <- st_as_sf(sp, coords = c("longitude", "latitude"), crs = 4326)

# Definir a distância do buffer (em unidades do sistema de coordenadas do shapefile)
distancia_buffer <- 150000  # por exemplo, 1000 metros

# Criar buffer ao redor dos pontos
buffers <- st_buffer(geometry, dist = distancia_buffer)

# Corrigir geometrias inválidas
buffers <- st_make_valid(buffers)

# Dissolver os buffers em um único polígono
buffers_dissolvidos <- st_union(buffers)

# Corrigir geometrias inválidas
shapefile_corrigido <- st_make_valid(buffers_dissolvidos)

interseccao <- st_intersection(shapefile_corrigido, lim)
buffers_dissolvidos_interseccao <- st_union(interseccao)

# Salvar o resultado em um novo shapefile
setwd("E:/Modelagem_doutorado/shape_buffer")

st_write(buffers_dissolvidos_interseccao, paste0(tx, ".shp"))
i <- i + 1
}

# Mensagem de conclusão
cat("Buffer criado e salvo com sucesso!\n")
