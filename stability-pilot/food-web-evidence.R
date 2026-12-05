# A seed inventory. Each row represents a source-supported resource-to-consumer
# link at the monitoring resolution. Source scope is retained for sensitivity runs.
link_records <- function(resource_group, resource, consumer_group, consumer, scope, source, note) {
  data.frame(resource_group, resource, consumer_group, consumer, scope, source, note)
}

blue_crab_diet <- "https://www.scielo.br/j/isz/a/P5sbdM56sLQqS3DxRpHtKJQ/?format=pdf&lang=pt#page=3"

food_web_links <- rbind(
  link_records("macrofauna_bentonica", c("Uromunna peterseni", "Sinelobus stanfordi",
    "Monokalliapseudes schubarti"), "crustaceos", "Callinectes sapidus", "estuary_diet",
    blue_crab_diet, "Table 1; Tanais stanfordi and Kalliapseudes schubartii mapped to monitoring names."),
  link_records("crustaceos", c("Penaeus paulensis", "Palaemon argentinus"),
    "crustaceos", "Callinectes sapidus", "estuary_diet", blue_crab_diet,
    "Table 1; Farfantepenaeus paulensis and Palaemonetes argentinus mapped to monitoring names."),
  link_records("peixes", "Micropogonias furnieri", "crustaceos", "Callinectes sapidus",
    "estuary_diet", blue_crab_diet, "Discussion identifies croaker from fish remains in crab gut contents."),
  link_records("crustaceos", c("Penaeus paulensis", "Callinectes sapidus"),
    "aves", "Egretta caerulea", "estuary_diet",
    "https://www.scielo.br/j/isz/a/VnFVd4C4RLPCrSpJSdtjxxH/?lang=en",
    "Tables II and III, regurgitations at an estuary breeding colony."),
  link_records("macrofauna_bentonica", c("Erodona mactroides", "Heleobia australis"),
    "crustaceos", "Callinectes sapidus", "estuary_diet",
    "https://periodicos.furg.br/atlantica/article/download/2693/1469/0",
    "Table 1, blue crab gut contents."),
  link_records("macrofauna_bentonica", c("Uromunna peterseni", "Monokalliapseudes schubarti",
    "Heleobia australis", "Sinelobus stanfordi", "Dies fluminensis", "Mellita mangrovi"),
    "peixes", "Syngnathus folletti", "estuary_diet",
    "https://www.scielo.br/j/ni/a/LRV49ZSfnVdddnKXzWjZhnG/?lang=en",
    "Results and Fig. 3; historical Kalliapseudes schubartii and Tanais stanfordi mapped to monitoring names."),
  link_records("macrofauna_bentonica", "Monokalliapseudes schubarti",
    "peixes", "Micropogonias furnieri", "estuary_diet",
    "https://doi.org/10.1111/j.1439-0485.2005.00048.x",
    "Stomach contents; Kalliapseudes schubartii mapped to Monokalliapseudes schubarti."),
  link_records("fitoplancton", "Ceratoneis closterium", "zooplancton", "Acartia tonsa",
    "estuary_experiment", "https://doi.org/10.2307/1352405",
    "Local enclosure grazing study; diatom reported as Cylindrotheca closterium."),
  link_records("macrofauna_bentonica", c("Erodona mactroides", "Heleobia australis"),
    "peixes", "Pogonias cromis", "estuary_and_coast_diet",
    "https://repositorio.unesp.br/entities/publication/fc079eb2-8dae-4ecc-b944-c23725b8676c/full",
    "Stomach contents from estuary and coast. Monitoring retains the historical regional name P. cromis; locally P. courbina per doi:10.1371/journal.pone.0216280."),
  link_records("peixes", c("Brevoortia pectinata", "Anchoa marinii", "Engraulis anchoita",
    "Lycengraulis grossidens", "Urophycis brasiliensis", "Porichthys porosissimus",
    "Jenynsia lineata", "Atherinella brasiliensis", "Prionotus punctatus",
    "Ctenosciaena gracilicirrhus", "Cynoscion guatucupa", "Micropogonias furnieri"),
    "aves", "Sterna hirundo", "estuary_and_coast_diet",
    "https://laatm.furg.br/images/pdf/articles/009-BugonieVoorenIbis146438-453DietSternaHirundo.pdf",
    "Named fish prey in Table 5, pooled mouth and coastal roosts; monitoring does not resolve prey size.")
)

# Supply any independently reviewed prey pools here. Names are consumer node IDs,
# values are vectors of resource node IDs (group::taxon). Each pool should document
# appropriate prey size, habitat and accessibility. Keep the evidence for that
# decision with the pool. The documented diet itself does not define the null pool.
reviewed_prey_pools <- list()
