# ====================================================================
# mLLMCelltype + PCSS — kompletny setup i adnotacja (REFERENCJA)
# ====================================================================
# Cel: adnotacja typów komórek przez konsensus wielu LLM,
#      z użyciem DARMOWYCH modeli PCSS (grant) zamiast płatnych API.
#
# Uruchamiaj LOKALNIE na Macu (Positron), SEKCJAMI (nie cały naraz).
# Każda sekcja ma opis CO i DLACZEGO.
#
# Co tu znajdziesz:
#   1. Instalacja mLLMCelltype z GitHuba
#   2. Konfiguracja klucza PCSS (.Renviron)
#   3. Test połączenia z PCSS
#   4. Jak mLLMCelltype kieruje modele do providerów (kluczowe!)
#   5. Konfiguracja PCSS jako endpointu (base_urls)
#   6. Uruchomienie konsensusu w kontekście raka
#   7. Przetworzenie i zapis wyników
# ====================================================================


# ====================================================================
# SEKCJA 1 — INSTALACJA mLLMCelltype z GITHUBA  (uruchom RAZ)
# ====================================================================
# mLLMCelltype nie jest na CRAN — instalujemy z repozytorium GitHub.
# Pakiet ma kod R w PODKATALOGU "R", stąd argument subdir="R".
#
#   subdir = "R"        -> kod R pakietu leży w repo w folderze R/, nie w korzeniu
#   upgrade = "never"   -> NIE aktualizuj automatycznie innych pakietów
#                          (chroni przed zepsuciem działającego środowiska)
#   quiet = FALSE       -> pokazuj postęp
#
# UWAGA: instalacja pociągnie zależności (httr2, jsonlite, itp.).
#        Na Macu kompilacja działa (w przeciwieństwie do gołego R na Eagle).

if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

remotes::install_github(
  "cafferychen777/mLLMCelltype",
  subdir  = "R",
  upgrade = "never"
)

# Sprawdzenie, że się zainstalował:
# requireNamespace("mLLMCelltype", quietly = TRUE)   # ma dać TRUE


# ====================================================================
# SEKCJA 2 — KLUCZ PCSS w .Renviron  (raz; klucz NIGDY w skrypcie!)
# ====================================================================
# Klucz API to SEKRET (jak hasło). Trzymamy go w pliku ~/.Renviron,
# a w kodzie czytamy przez Sys.getenv() — dzięki temu klucz nie trafia
# do skryptów, repozytoriów ani czatów.
#
# JAK USTAWIĆ (jednorazowo):
#   1. W konsoli R:  file.edit("~/.Renviron")
#   2. Dodaj linię (bez spacji wokół =, bez cudzysłowów):
#        PCSS_API_KEY=sk-1_twoj_klucz
#   3. Zapisz plik.
#   4. ZRESTARTUJ R (Session > Restart R) — .Renviron wczytuje się TYLKO przy starcie!
#
# Sprawdzenie (NIE pokazuje klucza, tylko długość):
nchar(Sys.getenv("PCSS_API_KEY"))   # > 0 = OK (np. 25)


# ====================================================================
# SEKCJA 3 — TEST POŁĄCZENIA z PCSS  (przed adnotacją)
# ====================================================================
# Sprawdzamy: klucz działa, jakie są dokładne nazwy modeli,
# czy model odpowiada sensownie. Czysty httr2 — bez mLLMCelltype.

library(httr2)

PCSS_BASE <- "https://llm.hpc.psnc.pl/v1"   # endpoint OpenAI-compatible (LiteLLM)
key <- Sys.getenv("PCSS_API_KEY")

# 3a. Lista modeli — poznaj DOKŁADNE nazwy do pola "model"
resp <- request(PCSS_BASE) |>
  req_url_path_append("models") |>
  req_headers(Authorization = paste("Bearer", key)) |>
  req_perform()
modele <- vapply(resp_body_json(resp)$data, function(m) m$id, character(1))
cat("Dostępne modele PCSS:\n"); print(modele)

# 3b. Testowe zapytanie
resp2 <- request(PCSS_BASE) |>
  req_url_path_append("chat", "completions") |>
  req_headers(Authorization = paste("Bearer", key), `Content-Type` = "application/json") |>
  req_body_json(list(
    model = "DeepSeek-V3.1-vLLM",
    messages = list(list(role = "user",
      content = "W jednym zdaniu: jaki typ komorki tarczycy wyraza TG, TPO, PAX8?")),
    stream = FALSE, temperature = 0
  )) |>
  req_perform()
cat("\nOdpowiedź:\n", resp_body_json(resp2)$choices[[1]]$message$content, "\n")


# ====================================================================
# SEKCJA 4 — JAK mLLMCelltype KIERUJE MODELE DO PROVIDERÓW (kluczowe!)
# ====================================================================
# mLLMCelltype rozpoznaje providera po PREFIKSIE nazwy modelu (regex),
# a my możemy NADPISAĆ adres (base_url) każdego providera na PCSS.
#
# Rozpoznawane prefiksy (z kodu get_provider.R):
#   ^deepseek-          -> provider "deepseek"
#   ^(qwen|qwq-)        -> provider "qwen"
#   ^(glm-|chatglm)     -> provider "zhipu"
#   ^gpt- / ^o[0-9]     -> provider "openai"
#   ^claude-            -> provider "anthropic"
#   ^gemini-            -> provider "gemini"
#
# DLATEGO z modeli PCSS wybieramy te, których nazwa pasuje do prefiksu:
#   DeepSeek-V3.1-vLLM  -> deepseek   (pasuje do ^deepseek-)
#   Qwen2.5:72b         -> qwen       (pasuje do ^qwen)
#   GLM-5.1             -> zhipu      (pasuje do ^glm-)
#
#   llama3.3:70b        -> BRAK prefiksu -> mLLMCelltype go NIE rozpozna.
#                          Pomijamy (mamy 3 lepsze). Ewentualnie rejestracja
#                          custom modelu — niepotrzebne tutaj.
#
# UWAGA (do sprawdzenia przy 1. uruchomieniu): dopasowanie prefiksu może być
# wrażliwe na wielkość liter. Jeśli "DeepSeek-V3.1-vLLM" nie zostanie rozpoznany,
# spróbuj wersji małymi literami z listy /v1/models albo modelu "deepseek-..." .


# ====================================================================
# SEKCJA 5 — WCZYTANIE MARKERÓW + KONFIGURACJA PCSS
# ====================================================================
library(mLLMCelltype)

# Markery per klaster (wyjście Seurat FindAllMarkers) — format wymagany przez mLLMCelltype
markers <- read.csv(
  "/Users/joanna/Library/Mobile Documents/com~apple~CloudDocs/spatial_transcriptomics/dane/banksy_markers_all_clusters.csv"
)

# Trzy modele PCSS do KONSENSUSU (różni twórcy -> różne błędy -> sensowny konsensus)
models <- c("DeepSeek-V3.1-vLLM", "Qwen2.5:72b", "GLM-5.1")

# Ten sam klucz PCSS dla każdego providera, na który routujemy
api_keys <- list(
  deepseek = Sys.getenv("PCSS_API_KEY"),
  qwen     = Sys.getenv("PCSS_API_KEY"),
  zhipu    = Sys.getenv("PCSS_API_KEY")
)

# Nadpisanie adresu KAŻDEGO providera na endpoint PCSS
base_urls <- list(
  deepseek = "https://llm.hpc.psnc.pl/v1",
  qwen     = "https://llm.hpc.psnc.pl/v1",
  zhipu    = "https://llm.hpc.psnc.pl/v1"
)


# ====================================================================
# SEKCJA 6 — KONSENSUS W KONTEKŚCIE RAKA (sedno!)
# ====================================================================
# tissue_name JEST KLUCZOWE: mówi modelom, że to NOWOTWÓR.
# Bez tego LLM domyślnie zakłada zdrową tarczycę i nazywa wszystko
# "tyreocytami" (tak utknęła bioinformatyczka). Z kontekstem raka modele
# rozpoznają komórki nowotworowe, dedyferencjację, EMT, immune w TME.

wyniki <- interactive_consensus_annotation(
  input       = markers,
  tissue_name = "human poorly differentiated thyroid carcinoma (PDTC)",  # <- KONTEKST RAKA
  models      = models,
  api_keys    = api_keys,
  base_urls   = base_urls,
  top_gene_count = 15        # ile top markerów na klaster podać modelom
)

# Podgląd adnotacji konsensusu per klaster
print(wyniki$final_annotations)


# ====================================================================
# SEKCJA 7 — ZAPIS WYNIKÓW
# ====================================================================
saveRDS(wyniki, "/Users/joanna/Library/Mobile Documents/com~apple~CloudDocs/spatial_transcriptomics/dane/mLLM_wyniki_9klastrow.rds")

# Tabela klaster -> typ komórki do CSV
adn <- data.frame(
  cluster   = names(wyniki$final_annotations),
  cell_type = unlist(wyniki$final_annotations)
)
write.csv(adn,
  "/Users/joanna/Library/Mobile Documents/com~apple~CloudDocs/spatial_transcriptomics/dane/mLLM_adnotacja_9klastrow.csv",
  row.names = FALSE)


# ====================================================================
# PLAN B (gdyby routing mLLMCelltype się stawiał)
# ====================================================================
# Jeśli mLLMCelltype nie rozpozna nazw modeli PCSS (case-sensitivity,
# quirki providerów), mamy zapasowy, w pełni przezroczysty skrypt
# konsensusu, który woła API PCSS WPROST (httr2) i sam liczy głosowanie.
# Ta sama metoda (konsensus wielu LLM), pełna kontrola, gwarantowane działanie.
# (Do napisania na życzenie — patrz rozmowa.)
#
# UWAGA: to PIERWSZY PRZEBIEG na 9 grubych klastrach (res=0.1).
# Wynik finalny dopiero po przeklastrowaniu (Tor 1, res 0.5-0.8) + scoringu (Tor 2).
