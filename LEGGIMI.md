# Datalogger 9 – app Android (CoreS3 + WT1/WT2/WT3)

## Contenuto
- index.html, src/main.js: l'app
- firmware/datalogger_cores3.ino: firmware da caricare sul CoreS3 (serve per i comandi nuovi)
- .github/workflows/apk.yml: GitHub crea l'APK da solo

## Come ottenere l'APK
1. Carica tutti i file (anche la cartella .github) nel repository GitHub, sostituendo i vecchi.
2. Scheda Actions → attendi la spunta verde → scarica "Datalogger9-apk" → installa app-debug.apk.

## Connessione
Come la tua vecchia app: si connette solo quando premi il pulsante, nessuna riconnessione automatica.
L'ora viene inviata da sola alla prima connessione se il sensore non ce l'ha.

## Connessione persa
Compare "Riconnetti a ...": si ricollega all'ultimo sensore senza la finestra di scelta.
La microSD del sensore continua a registrare anche senza telefono.

## Comandi verso il sensore
12 QNH · 13 calibrazione WT (maschera WT1=1, WT2=2, WT3=4) · 14 aggiorna batterie · 15 modalità (0 completo, 1 solo WT)
16 segna evento (colonna "evento" = 2 nel CSV) · 17 pacchetto unico da 205 byte (se il telefono ha MTU grande)

## Dati al telefono, 10 volte al secondo
- MTU grande (Android di solito sì): un'unica notifica 0x30 = pacchetto principale 148 byte + aggiuntivo 56 byte
- altrimenti blocchi da 19 byte: 0x20-0x22 (WT3, quota assoluta, QNH, batterie, eventi, spazio SD) e poi 0-7
La tua app vecchia continua a funzionare: ignora i blocchi 0x20-0x22 e non chiede il pacchetto unico.

## Icona
assets/icon-only.png (icona classica), assets/icon-foreground.png + icon-background.png (icona adattiva Android).
Per cambiarla sostituisci questi file (1024x1024) e rifai la build.

## GPS del telefono
Interruttore "Usa il GPS del telefono": velocità al suolo, rotta, quota GPS, distanza dal punto di partenza, QNH proposto.
Con il sensore collegato l'app manda la posizione (comando 18, 1 volta al secondo) e il CoreS3 la scrive nel CSV:
colonne lat, lon, gpsAlt_m, gs_kmh, trk_deg, gps_utc (vuote se non arriva la posizione da più di 5 s).
Da un file aperto nei grafici: "Esporta traccia GPX" e "Esporta IGC".
L'app deve restare aperta (lo schermo resta acceso).

## Quota corretta (sfasamento barometrico da rotore)
Filtro di Kalman: barometro + GPS + accelerometro. Nell'app: "Quota corretta" e "Sfasamento barometro" nella scheda Volo,
e grafici "Quota corretta, barometro e GPS" e "Sfasamento del barometro" (anche sui file aperti, con passaggio avanti e indietro).

## Analisi dopo il volo (cartella analisi)
Sul PC:  pip install numpy   poi   python analisi_volo.py VOLO.csv
Crea VOLO_analisi.html (riepilogo, mappa, grafici), VOLO_corretto.csv (con quota_corretta_m, errore_baro_m, vz_ms, fase),
VOLO.gpx e VOLO.kml (traccia 3D per Google Earth).

## WBV / HEMS Analyzer (analisi/wbv_analyzerELI.py, versione 1.30.0)
Pulsante giallo "GPS - traccia percorso": mappa del percorso dal file della microSD (colonne lat/lon), colorata per
vibrazione a_v ISO 2631-1 (1 s), con eventi, urti, link a Google Maps, quota corretta, KML/GPX/PNG/CSV.
Riga di comando: python wbv_analyzerELI.py VOLO.csv --solo-gps   oppure   --gps (analisi completa + mappa).

## IMPORTANTE: 4 connessioni Bluetooth (telefono + WT1 + WT2 + WT3)
NimBLE-Arduino di serie permette 3 connessioni. Prima di compilare:
Documenti\Arduino\libraries\NimBLE-Arduino\src\nimconfig.h -> cerca MAX_CONNECTIONS -> #define CONFIG_BT_NIMBLE_MAX_CONNECTIONS 4
Se non lo fai, Arduino mostra un avviso, il CoreS3 scrive "BLE MAX 3" e collega solo WT1 e WT2 (WT3 resta spento).
Su Core2 (ESP32 classico) il limite di 3 e' dentro il core Arduino: telefono + WT1 + WT2 al massimo.

## Core2 v1.3 (firmware/datalogger_core2.ino)
Arduino IDE: Scheda "M5Core2" (pacchetto esp32 di Espressif), PSRAM Enabled, Partition "16M Flash (3MB APP/9.9MB FATFS)".
Stesse librerie del CoreS3. DoF10 sulla porta A rossa. Non serve modificare nimconfig.h.
Limiti del Core2: telefono + WT1 + WT2 (niente WT3), niente modalita' chiavetta USB.
Tutto il resto e' uguale: app, GPS, eventi, QNH, calibrazione, file CSV identici (colonne WT3 a zero),
analisi_volo.py e wbv_analyzerELI.py (pulsante GPS) funzionano senza modifiche.
