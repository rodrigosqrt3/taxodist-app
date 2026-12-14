# Example taxa shared by app.R and build_cache.R. Shiny sources files in R/
# automatically before app.R runs.
#
# The shuffle pool contains only names that The Taxonomicon resolves to a
# single biological entry, so shuffled examples never trigger homonym
# warnings. build_cache.R reports any pool name that becomes ambiguous.

shuffle_pool <- c(
  "Tyrannosaurus", "Triceratops", "Carnotaurus", "Velociraptor", "Spinosaurus", "Stegosaurus", "Brachiosaurus", "Diplodocus",
  "Struthio", "Gallus", "Anas", "Columba", "Falco", "Corvus", "Ara", "Spheniscus", "Aptenodytes", "Tyto", "Bubo",
  "Homo", "Vulpes", "Canis", "Felis", "Giraffa", "Hippopotamus", "Sus", "Ovis", "Capra", "Ornithorhynchus", "Rattus", "Loxodonta",
  "Crocodylus", "Alligator", "Chamaeleo", "Varanus", "Naja", "Boa", "Iguana", "Rana", "Xenopus", "Ambystoma",
  "Delphinus", "Balaenoptera", "Carcharodon", "Gadus", "Salmo", "Latimeria", "Thunnus", "Hippocampus", "Danio",
  "Drosophila", "Apis", "Bombus", "Atta", "Bombyx", "Anopheles", "Aedes", "Gekko", "Danaus", "Manduca",
  "Quercus", "Pinus", "Ginkgo", "Araucaria", "Eucalyptus", "Arabidopsis", "Zea", "Oryza", "Triticum", "Solanum",
  "Saccharomyces", "Agaricus", "Aspergillus", "Penicillium", "Schizosaccharomyces", "Neurospora", "Pleurotus",
  "Escherichia", "Vibrio", "Nicotiana", "Streptococcus", "Pseudomonas", "Helianthus", "Lactobacillus",
  "Toxoplasma", "Trypanosoma", "Paramecium", "Chlamydomonas", "Euglena", "Tetrahymena", "Dictyostelium",
  # Added in 1.2.0; each was checked to resolve to a single Taxonomicon entry.
  "Allosaurus", "Ankylosaurus", "Parasaurolophus", "Pachycephalosaurus", "Archaeopteryx", "Pteranodon", "Dimetrodon", "Tiktaalik",
  "Ailuropoda", "Gorilla", "Pongo", "Hylobates", "Lemur", "Bradypus", "Myrmecophaga", "Orcinus", "Physeter", "Tursiops",
  "Erinaceus", "Talpa", "Didelphis", "Macropus", "Phascolarctos", "Vombatus", "Tachyglossus", "Smilodon", "Mammuthus",
  "Aquila", "Passer", "Pavo", "Phoenicopterus", "Casuarius", "Testudo", "Dendrobates",
  "Loligo", "Helix", "Lumbricus", "Asterias", "Strongylocentrotus", "Caenorhabditis", "Limulus", "Latrodectus", "Homarus",
  "Daphnia", "Periplaneta", "Coccinella",
  "Rosa", "Welwitschia", "Sequoia", "Nepenthes", "Cocos", "Marchantia", "Sphagnum", "Cycas",
  "Cantharellus", "Morchella", "Plasmodium", "Volvox", "Physarum", "Emiliania", "Deinococcus"
)

# Clickable pairs shown under "Try these" in the pairwise tab.
example_pairs <- list(
  c("Tyrannosaurus", "Velociraptor"),
  c("Homo", "Quercus"),
  c("Nomingia", "Huanansaurus")
)

clade_examples <- list(
  list(clade = "Theropoda",  taxa = c("Tyrannosaurus", "Velociraptor", "Spinosaurus", "Carnotaurus", "Triceratops", "Brachiosaurus")),
  list(clade = "Dinosauria", taxa = c("Tyrannosaurus", "Triceratops", "Brachiosaurus", "Velociraptor", "Homo", "Quercus")),
  list(clade = "Amniota",    taxa = c("Homo", "Vulpes", "Canis", "Tyrannosaurus", "Drosophila", "Quercus"))
)

example_taxa <- function() {
  c("Tyrannosaurus", "Velociraptor", "Triceratops", "Brachiosaurus", "Homo", "Quercus")
}

# Master list (species pool) and samples for the taxonomic distinctness tab:
# mostly the genera of the taxobase reference data set shipped with taxodist,
# with names that match several entries (Python, Panthera, Equus, Ursus,
# Amanita, Octopus) replaced by unambiguous ones.
distinctness_pool <- function() {
  c("Tyrannosaurus", "Velociraptor", "Triceratops", "Brachiosaurus", "Stegosaurus",
    "Ankylosaurus", "Spinosaurus", "Diplodocus", "Gallus", "Struthio", "Falco",
    "Corvus", "Spheniscus", "Aquila", "Ara", "Passer", "Homo", "Vulpes", "Canis",
    "Loxodonta", "Tursiops", "Gorilla", "Hippopotamus", "Giraffa", "Crocodylus", "Naja",
    "Varanus", "Testudo", "Rana", "Ambystoma", "Xenopus", "Dendrobates", "Danio",
    "Carcharodon", "Salmo", "Thunnus", "Drosophila", "Apis", "Danaus", "Periplaneta",
    "Quercus", "Pinus", "Arabidopsis", "Zea", "Rosa", "Saccharomyces", "Agaricus",
    "Aspergillus", "Latimeria", "Asterias", "Lumbricus")
}

# Example community table (samples x taxa, presence/absence).
distinctness_example <- function() {
  samples <- list(
    dinosaurs  = c("Tyrannosaurus", "Velociraptor", "Spinosaurus", "Triceratops", "Stegosaurus", "Diplodocus"),
    vertebrates = c("Homo", "Canis", "Gallus", "Crocodylus", "Rana", "Danio", "Carcharodon"),
    broad      = c("Homo", "Drosophila", "Quercus", "Saccharomyces", "Agaricus", "Lumbricus", "Zea", "Asterias")
  )
  taxa <- unique(unlist(samples))
  comm <- t(vapply(samples, function(s) as.integer(taxa %in% s), integer(length(taxa))))
  colnames(comm) <- taxa
  comm
}

# Example for the "Compare sources" tab: names spread across the tree of life,
# all of them cached for every source by build_cache.R.
compare_example_taxa <- function() {
  c("Homo", "Canis", "Gallus", "Danio", "Drosophila", "Apis", "Quercus", "Zea", "Saccharomyces")
}

# Example community table for the "Community analyses" tab (samples x taxa,
# abundances). Every taxon is a genus of the taxobase reference data set
# shipped with taxodist, whose precomputed distance matrix lets the example
# run offline; names that match several entries (Python, Panthera, Equus,
# Ursus, Amanita, Octopus) are not used, so the table also resolves cleanly
# in every source.
community_example <- function() {
  samples <- list(
    coast      = c(Carcharodon = 2, Thunnus = 6, Tursiops = 3, Asterias = 9, Spheniscus = 5),
    freshwater = c(Salmo = 7, Danio = 12, Rana = 4, Xenopus = 3, Ambystoma = 2),
    woodland   = c(Quercus = 15, Pinus = 8, Corvus = 3, Passer = 6, Apis = 20, Danaus = 5,
                   Lumbricus = 30, Aspergillus = 4),
    savanna    = c(Loxodonta = 4, Aquila = 2, Struthio = 3, Varanus = 2, Naja = 1,
                   Testudo = 2, Homo = 5, Canis = 3),
    mesozoic   = c(Tyrannosaurus = 1, Velociraptor = 3, Triceratops = 4, Brachiosaurus = 2,
                   Stegosaurus = 2, Diplodocus = 2, Crocodylus = 3),
    farm       = c(Gallus = 20, Zea = 50, Rosa = 4, Homo = 3, Canis = 2, Apis = 10,
                   Drosophila = 40, Periplaneta = 5, Saccharomyces = 6)
  )
  taxa <- unique(unlist(lapply(samples, names)))
  comm <- t(vapply(samples, function(s) {
    out <- stats::setNames(numeric(length(taxa)), taxa)
    out[names(s)] <- s
    out
  }, numeric(length(taxa))))
  colnames(comm) <- taxa
  comm
}

# Precomputed reference distances of the community example (reciprocal
# metric, The Taxonomicon), from taxobase: no request is needed.
community_example_distances <- function() {
  taxodist::taxobase$matrix
}

# Every name the app suggests; build_cache.R pre-fetches them all.
all_example_taxa <- function() {
  unique(c(
    shuffle_pool,
    compare_example_taxa(),
    colnames(community_example()),
    unlist(example_pairs),
    unlist(lapply(clade_examples, `[[`, "taxa")),
    vapply(clade_examples, `[[`, character(1), "clade"),
    example_taxa(),
    distinctness_pool(),
    "Spinosaurus", "Allosaurus", "Fakeosaurus", "Imaginarius"
  ))
}
