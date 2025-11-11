
## memoria
rm(list = ls()) # Limpa memoria do ambiente 
memory.limit(1000000) # Limite de memoria para o script utilizar


## packages
library(spocc)
library(tidyverse)
library(rgbif)
library(taxize)


# check loaded packeges
search()

# directory
setwd("G:/Pos-Doc - Interações/occ_plantas")
getwd()
dir()

###---------------------------------------------------------------------------------------###

# species list

sp.enm <- c("Dicliptera ciliaris",
            "Justicia aequilabris",
            "Justicia triloba",
            "Ruellia asperula",
            "Ruellia bahiensis",
            "Bomarea edulis",
            "Hippeastrum elegans",
            "Hippeastrum stylosum",
            "Mandevilla scabra",
            "Adenocalymma acutissimum",
            "Fridericia erubescens",
            "Fridericia speciosa",
            "Pyrostegia venusta",
            "Zeyheria tuberculosa",
            "Aechmea aquilega",
            "Aechmea leptantha",
            "Aechmea lingulata",
            "Billbergia porteana",
            "Bromelia antiacantha",
            "Bromelia karatas",
            "Bromelia laciniosa",
            "Dyckia densiflora",
            "Dyckia elongata",
            "Dyckia pernambucana",
            "Dyckia maracasensis",
            "Dyckia pernambucana",
            "Neoglaziovia variegata",
            "Tillandsia didisticha",
            "Tillandsia gardneri",
            "Tillandsia juncea",
            "Tillandsia loliacea",
            "Tillandsia pohliana",
            "Tillandsia polystachia",
            "Tillandsia recurvata",
            "Tillandsia streptocarpa",
            "Tillandsia stricta",
            "Tillandsia tenuifolia",
            "Tillandsia tricholepsis",
            "Arrojadoa penicillata",
            "Arrojadoa rhodantha",
            "Brasiliopuntia brasiliensis",
            "Melocactus azureus",
            "Melocactus bahiensis",
            "Melocactus conoideus",
            "Melocactus deinacanthus",
            "Melocactus lanssensianus",
            "Melocactus oreas",
            "Melocactus pachyacanthus",
            "Melocactus salvadorensis",
            "Melocactus violaceus",
            "Melocactus zehntneri",
            "Pereskia bahiensis",
            "Pereskia grandifolia",
            "Pereskia stenantha",
            "Pilosocereus chrysostele",
            "Pilosocereus glaucochrous",
            "Tacinga inamoena",
            "Tacinga funalis",
            "Tacinga palmadora",
            "Ipomoea hederifolia",
            "Ipomoea longistaminea",
            "Costus spiralis",
            "Jatropha mollissima",
            "Jatropha mutabilis",
            "Jatropha ribifolia",
            "Calliandra depauperata",
            "Calliandra dysantha",
            "Calliandra leptopoda",
            "Calliandra parvifolia",
            "Chamaecrista fasciculata",
            "Erythrina mulungu",
            "Erythrina velutina",
            "Erythrina verna",
            "Sinningia nordestina",
            "Leonotis nepetifolia",
            "Ameroglossum pernambucense",
            "Loranthus bicalyculatus",
            "Bakeridesia andrade-limae",
            "Helicteres baruensis",
            "Helicteres brevispira",
            "Helicteres eichleri",
            "Helicteres guazumifolia",
            "Helicteres heptandra",
            "Helicteres macropetala",
            "Helicteres muscosa",
            "Helicteres sacarolha",
            "Helicteres velutina",
            "Pavonia glazioviana",
            "Pavonia humifusa",
            "Waltheria indica",
            "Epidendrum cinnabarinum",
            "Rodriguezia bahiensis",
            "Passiflora edmundoi",
            "Manettia cordifolia",
            "Palicourea marcgravii",
            "Nicotiana glauca",
            "Nicotiana tabacum",
            "Cissus decidua",
            "Cissus simsiana"
)
sp.enm

#length(sp.enm)
# download data
i <-  1
for(i in 1:length(sp.enm)){
  
  #sp.syn = synonyms(sp.enm[i], db = 'itis')
    sp.syn <- sp.enm[i]
  
  re <- spocc::occ(query = sp.syn, from = c("gbif","iNaturalist"),
                 limit = 1000)
  da <- spocc::occ2df(re) 
  
  #transformando data em data.frame
  da <- spocc::occ2df(re) 
  da

  #transformando latitude e longitude em caracteres numericos
  da$latitude <- as.numeric(da$latitude)
  da$longitude <- as.numeric(da$longitude)
  da <- drop_na(da)
  readr::write_csv(da, paste0(sp.enm[i],".csv"))
  
  
}


###---------------------------------------------------------------------------------------###
