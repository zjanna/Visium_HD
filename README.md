# Visium_HD — adnotacja komórek w niskozróżnicowanym raku tarczycy (PDTC)

Analiza danych przestrzennych (10x Visium HD) z 2 próbek pacjentów z PDTC.
Cel: adnotacja typów i stanów komórkowych z naciskiem na 5 kategorii —
komórki nowotworowe pęcherzykowe, słabo zróżnicowane, CSC, EMT, immune (TME).

## ⚠️ Polityka danych

**Dane pacjentów NIE są w tym repozytorium** (prywatność + rozmiar plików).
Folder `dane/` oraz pliki `.rds/.h5/.csv/.xlsx` itp. są w `.gitignore`.
Dane żyją lokalnie oraz na klastrze Eagle (PCSS).

## Struktura

```
Visium_HD/
├── kody/                          # skrypty R (NA GitHubie)
│   ├── MKR-tarczyca-visium.R      # pipeline bioinformatyczki (referencja)
│   ├── audyt_tarczyca.R           # audyt obiektu (Eagle)
│   ├── audyt_markery_lokalnie.R   # audyt markerów (Mac, bez Seurata)
│   ├── tor1_przeklastrowanie.R    # przeklastrowanie res 0.5-0.8 (Eagle)
│   ├── tor2_scoring_sygnatur.R    # scoring CSC/EMT/diff (Eagle)
│   ├── test_pcss_api.R            # test połączenia PCSS LLM
│   └── mLLMCelltype_PCSS_setup.R  # adnotacja konsensusem LLM (PCSS)
├── dane/                          # dane — NIE na GitHubie (.gitignore)
├── PLAN_analizy_tarczyca_PDTC.md  # pełny plan 6 faz
└── README.md
```

## Środowisko

- **Mac (Positron):** lekkie zadania — adnotacja LLM, audyt markerów
- **Eagle / Altair (PCSS):** ciężkie — Seurat na obiekcie 4.46 GB, scoring, wizualizacje

## Klucze / sekrety

Klucz do PCSS LLM API trzymany w `~/.Renviron` (poza repo) jako `PCSS_API_KEY`,
czytany w kodzie przez `Sys.getenv("PCSS_API_KEY")`. Endpoint: `https://llm.hpc.psnc.pl/v1`.

## Status

Faza 1 (audyt) zakończona. Skrypty Tor 1/2 gotowe (czekają na Seurata na Eagle).
Adnotacja mLLMCelltype + PCSS — w toku (konfiguracja routingu modeli).
Szczegóły: `PLAN_analizy_tarczyca_PDTC.md`.
