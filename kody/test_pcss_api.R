# ====================================================================
# TEST POŁĄCZENIA z PCSS LLM API (przed mLLMCelltype)
# ====================================================================
# Sprawdza: czy klucz działa, jakie są DOKŁADNE nazwy modeli,
#           czy DeepSeek odpowiada sensownie na pytanie biologiczne.
# Uruchom LOKALNIE na Macu (Positron). Klucz czytany z ~/.Renviron.
# ====================================================================

library(httr2)
library(jsonlite)

# --- Klucz z .Renviron (NIE wpisuj go tutaj!) ---
key <- Sys.getenv("PCSS_API_KEY")
if (key == "") {
  stop("Brak PCSS_API_KEY. Dodaj do ~/.Renviron linię:\n",
       "  PCSS_API_KEY=twoj_klucz\n",
       "potem zrestartuj R (Session > Restart R).")
}

base <- "https://llm.hpc.psnc.pl/v1"

# ====================================================================
# 1. LISTA MODELI — poznajemy dokładne nazwy do pola "model"
# ====================================================================
cat("=== Dostępne modele (/v1/models) ===\n")
resp_models <- request(base) |>
  req_url_path_append("models") |>
  req_headers(Authorization = paste("Bearer", key)) |>
  req_error(is_error = function(resp) FALSE) |>   # nie przerywaj na błędzie
  req_perform()

if (resp_status(resp_models) != 200) {
  cat("BŁĄD HTTP", resp_status(resp_models), "- sprawdź klucz.\n")
  print(resp_body_string(resp_models))
  stop("Nie udało się pobrać listy modeli.")
}

models <- resp_body_json(resp_models)
model_ids <- vapply(models$data, function(m) m$id, character(1))
for (m in model_ids) cat("  -", m, "\n")

# ====================================================================
# 2. TEST ZAPYTANIA — DeepSeek na pytaniu z biologii tarczycy
# ====================================================================
# Dostosuj nazwę, jeśli /v1/models pokazało inną (np. "DeepSeek-V3.1-vLLM")
model_test <- "DeepSeek-V3.1-vLLM"

cat("\n=== Test zapytania do:", model_test, "===\n")
resp_chat <- request(base) |>
  req_url_path_append("chat", "completions") |>
  req_headers(
    Authorization  = paste("Bearer", key),
    `Content-Type` = "application/json"
  ) |>
  req_body_json(list(
    model = model_test,
    messages = list(list(
      role = "user",
      content = "W jednym zdaniu: jaki typ komorki w tarczycy charakteryzuje sie ekspresja genow TG, TPO i PAX8?"
    )),
    stream = FALSE,
    temperature = 0
  )) |>
  req_error(is_error = function(resp) FALSE) |>
  req_perform()

if (resp_status(resp_chat) != 200) {
  cat("BŁĄD HTTP", resp_status(resp_chat), "\n")
  print(resp_body_string(resp_chat))
  cat("\nWSKAZÓWKA: jeśli błąd 404/400 o modelu — użyj dokładnej nazwy z listy wyżej.\n")
} else {
  ans <- resp_body_json(resp_chat)
  cat("\nODPOWIEDŹ MODELU:\n")
  cat(ans$choices[[1]]$message$content, "\n")
  cat("\n=== POŁĄCZENIE DZIAŁA — możemy podłączyć mLLMCelltype ===\n")
}
