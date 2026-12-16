#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
analisi_volo.py - analisi dopo il volo dei file CSV del Datalogger 9 assi (CoreS3 + WT1/WT2/WT3 + GPS del telefono)

Uso:
    python analisi_volo.py VOLO.csv                 # crea VOLO_analisi.html, VOLO_corretto.csv, VOLO.gpx, VOLO.kml
    python analisi_volo.py VOLO.csv --qnh 1018.3    # QNH del giorno (solo per la quota pressione)
    python analisi_volo.py VOLO.csv --sigma-gps 6   # incertezza verticale del GPS in metri (predefinita 8)

Serve solo numpy:  pip install numpy

Legge tutti i formati:
  - microSD modalita' completa (L*.csv): ms, ax..az, ..., hPa, ..., lat, lon, gpsAlt_m, gs_kmh, trk_deg, gps_utc, evento
  - microSD modalita' solo WT (W*.csv): ms, wt1_..., tempC, hPa, ..., lat, lon, ...
  - registrazione sul telefono (sessioni dell'app)
  - file vecchi senza GPS (la correzione dello sfasamento del barometro richiede il GPS; senza, la quota viene solo ripulita)

QUOTA CORRETTA (sfasamento barometrico da flusso del rotore)
  Filtro di Kalman a 3 stati: quota h, velocita' verticale v, errore del barometro b.
    - barometro:      misura h + b   (preciso nel breve, sfasato dal rotore / velocita' / porte)
    - GPS:            misura h       (non disturbato dalla pressione, rumoroso, 1 volta al secondo)
    - accelerometro:  spinge h e v   (coglie i veri cambi di quota; se il barometro salta e l'accelerometro no, e' un disturbo)
  Poi passaggio all'indietro (smoother di Rauch-Tung-Striebel): ogni istante usa anche i dati successivi.
"""
import argparse, csv, json, math, os, sys
from datetime import datetime, timezone
import numpy as np

G = 9.80665


# ---------------------------------------------------------------- lettura
def leggi_csv(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f)
        head = [h.strip() for h in next(r)]
        rows = [row for row in r if len(row) >= len(head) - 1]
    cols = {}
    for j, h in enumerate(head):
        a = np.full(len(rows), np.nan)
        for i, row in enumerate(rows):
            if j < len(row):
                try:
                    a[i] = float(row[j])
                except ValueError:
                    pass
        cols[h] = a
    return head, rows, cols


def col(c, *names):
    for n in names:
        if n in c and np.isfinite(c[n]).any():
            return c[n]
    return None


# ---------------------------------------------------------------- utilita'
def quota_pressione(hpa, qnh=1013.25):
    return 44330.0 * (1.0 - np.power(hpa / qnh, 0.1903))


def haversine(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = p2 - p1, np.radians(lon2 - lon1)
    h = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * 6371000.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def lowpass(x, dt, tau):
    y = np.empty_like(x); a = dt / (tau + dt); acc = x[0]
    for i, v in enumerate(x):
        acc += a * (v - acc); y[i] = acc
    return y


def bins(t, x, edges, how="mean"):
    """media (o ultimo valore) di x in ciascun intervallo di tempo"""
    idx = np.searchsorted(edges, t, side="right") - 1
    ok = (idx >= 0) & (idx < len(edges) - 1) & np.isfinite(x)
    out = np.full(len(edges) - 1, np.nan)
    if how == "mean":
        s = np.bincount(idx[ok], weights=x[ok], minlength=len(out)); n = np.bincount(idx[ok], minlength=len(out))
        m = n > 0; out[m] = s[m] / n[m]
    elif how == "max":
        for i, v in zip(idx[ok], x[ok]):
            if not (out[i] >= v): out[i] = v
    else:  # last
        out[idx[ok]] = x[ok]
    return out


# ---------------------------------------------------------------- filtro di Kalman + RTS
def fusione_quota(t, baro, acc_v, gps, sig_gps=8.0, sig_baro=0.35, sig_acc=1.5, sig_bias=0.4, gate=4.0):
    """
    t [s], baro [m] (quota pressione), acc_v [m/s2] verticale (NaN se assente), gps [m] (NaN dove non c'e' un fix nuovo)
    Ritorna quota corretta, velocita' verticale, errore del barometro, maschera dei tratti in cui il barometro era disturbato
    """
    n = len(t)
    ha_gps = np.isfinite(gps).any()
    x = np.zeros(3); P = np.diag([25.0, 4.0, 400.0 if ha_gps else 1e-6])
    i0 = np.where(np.isfinite(baro))[0][0]
    g0 = gps[np.isfinite(gps)][:10]
    x[0] = np.median(g0) if ha_gps else baro[i0]
    x[2] = baro[i0] - x[0]
    xs_p = np.zeros((n, 3)); Ps_p = np.zeros((n, 3, 3)); xs = np.zeros((n, 3)); Ps = np.zeros((n, 3, 3)); Fs = np.zeros((n, 3, 3))
    disturbo = np.zeros(n, bool)
    qb = sig_bias ** 2 if ha_gps else 1e-8
    for k in range(n):
        dt = max(1e-3, t[k] - t[k - 1]) if k else 0.05
        a = acc_v[k] if np.isfinite(acc_v[k]) else 0.0
        sa = sig_acc if np.isfinite(acc_v[k]) else 3.0      # senza accelerometro: modello piu' libero
        F = np.array([[1, dt, 0], [0, 1, 0], [0, 0, 1.0]])
        x = F @ x + np.array([0.5 * a * dt * dt, a * dt, 0])
        Q = np.array([[dt ** 4 / 4, dt ** 3 / 2, 0], [dt ** 3 / 2, dt * dt, 0], [0, 0, 0]]) * sa * sa
        Q[2, 2] = qb * dt
        P = F @ P @ F.T + Q
        xs_p[k] = x; Ps_p[k] = P; Fs[k] = F
        # barometro: z = h + b
        if np.isfinite(baro[k]):
            H = np.array([1.0, 0, 1.0]); y = baro[k] - H @ x; S = H @ P @ H + sig_baro ** 2
            R = sig_baro ** 2
            if y * y > gate * gate * S:          # salto non confermato dall'accelerometro: disturbo di pressione
                disturbo[k] = True; R = (sig_baro * 30) ** 2; S = H @ P @ H + R
            K = P @ H / S; x = x + K * y; P = P - np.outer(K, H @ P)
        # GPS: z = h
        if np.isfinite(gps[k]):
            H = np.array([1.0, 0, 0]); y = gps[k] - x[0]; S = P[0, 0] + sig_gps ** 2
            if y * y < 36 * S:                   # scarta fix GPS assurdi
                K = P @ H / S; x = x + K * y; P = P - np.outer(K, H @ P)
        xs[k] = x; Ps[k] = P
    # passaggio all'indietro (Rauch-Tung-Striebel)
    xr = xs.copy(); Pr = Ps.copy()
    for k in range(n - 2, -1, -1):
        F = Fs[k + 1]
        try:
            C = Ps[k] @ F.T @ np.linalg.inv(Ps_p[k + 1])
        except np.linalg.LinAlgError:
            continue
        xr[k] = xs[k] + C @ (xr[k + 1] - xs_p[k + 1])
        Pr[k] = Ps[k] + C @ (Pr[k + 1] - Ps_p[k + 1]) @ C.T
    return xr[:, 0], xr[:, 1], xr[:, 2], disturbo, np.sqrt(np.maximum(Pr[:, 0, 0], 0))


# ---------------------------------------------------------------- analisi principale
def analizza(path, qnh=1013.25, sig_gps=8.0, hz=20.0):
    head, rows, c = leggi_csv(path)
    nome = os.path.splitext(os.path.basename(path))[0]
    ms = col(c, "ms")
    t = (ms - ms[0]) / 1000.0 if ms is not None else np.arange(len(rows)) / 10.0
    ok = np.isfinite(t)
    if not ok.all():
        t = np.where(ok, t, np.interp(np.arange(len(t)), np.where(ok)[0], t[ok]))

    hpa = col(c, "hPa")
    if hpa is None:
        sys.exit("Nel file manca la colonna hPa: non posso calcolare la quota.")
    baro_all = quota_pressione(hpa, qnh)

    # accelerometro: Core se presente, altrimenti WT1
    fonte = None
    for p in ("", "wt1_", "wt2_", "wt3_"):
        a3 = [col(c, p + "ax"), col(c, p + "ay"), col(c, p + "az")]
        if all(v is not None for v in a3) and np.nanmax(np.abs(np.vstack(a3))) > 0.2:
            fonte = (p[:-1].upper() if p else "Core"); A = np.vstack(a3).T; break
    lat, lon = col(c, "lat"), col(c, "lon")
    galt, gs, trk, gutc = col(c, "gpsAlt_m"), col(c, "gs_kmh"), col(c, "trk_deg"), col(c, "gps_utc")
    ev = col(c, "evento")

    # ricampionamento a hz (20 Hz): medie per intervallo
    dtb = 1.0 / hz
    edges = np.arange(t[0], t[-1] + dtb, dtb)
    tb = edges[:-1] + dtb / 2
    baro = bins(t, baro_all, edges)
    acc_v = np.full(len(tb), np.nan); gmag = np.full(len(tb), np.nan)
    if fonte:
        Ab = np.vstack([bins(t, A[:, i], edges) for i in range(3)]).T
        good = np.isfinite(Ab).all(1)
        if good.sum() > 10:
            Abf = Ab.copy()
            for i in range(3):
                Abf[:, i] = np.interp(tb, tb[good], Ab[good, i])
            glp = np.vstack([lowpass(Abf[:, i], dtb, 3.0) for i in range(3)]).T   # direzione della gravita' (media 3 s)
            gn = np.linalg.norm(glp, axis=1)
            acc_v = (np.einsum("ij,ij->i", Abf, glp) / gn - gn) * G                  # accelerazione verticale m/s2
            gmag = np.linalg.norm(Abf, axis=1)                                         # fattore di carico (g)
            acc_v[~good] = np.nan
        gmax_raw = np.nanmax(np.linalg.norm(A, axis=1)); gmin_raw = np.nanmin(np.linalg.norm(A, axis=1))
    # GPS: solo i fix nuovi (cambia gps_utc)
    gps_b = np.full(len(tb), np.nan)
    if galt is not None and gutc is not None:
        nuovo = np.isfinite(gutc) & np.isfinite(galt) & (np.concatenate([[True], np.diff(gutc) != 0]))
        idx = np.clip(np.searchsorted(edges, t[nuovo], side="right") - 1, 0, len(tb) - 1)
        gps_b[idx] = galt[nuovo]
    ha_gps = np.isfinite(gps_b).sum() >= 10

    vb = np.isfinite(baro)
    baro_i = np.interp(tb, tb[vb], baro[vb])
    h, vz, bias, dist_mask, sig_h = fusione_quota(tb, baro_i, acc_v, gps_b, sig_gps=sig_gps)

    # posizione e velocita' ricampionate
    lat_b = bins(t, lat, edges, "last") if lat is not None else np.full(len(tb), np.nan)
    lon_b = bins(t, lon, edges, "last") if lon is not None else np.full(len(tb), np.nan)
    gs_b = bins(t, gs, edges, "last") if gs is not None else np.full(len(tb), np.nan)
    trk_b = bins(t, trk, edges, "last") if trk is not None else np.full(len(tb), np.nan)
    for arr in (lat_b, lon_b, gs_b, trk_b):
        m = np.isfinite(arr)
        if m.sum() > 1:
            arr[:] = np.where(m, arr, np.interp(tb, tb[m], arr[m]))

    # ------------------------------------------------ fasi del volo
    h0 = np.nanmedian(h[: int(10 * hz)])
    agl = h - h0                                            # quota sopra il punto di decollo
    gs_ok = np.isfinite(gs_b)
    vz_s = lowpass(vz, dtb, 1.0)
    # decollo: sopra 2 m per 2 s (o piu' di 30 km/h); atterraggio: sotto 1 m e sotto 5 km/h per 5 s (isteresi: l'hovering basso resta volo)
    gsz = np.where(gs_ok, gs_b, 0.0)
    in_volo = np.zeros(len(tb), bool); stato = False; cnt = 0
    for k in range(len(tb)):
        if not stato:
            cnt = cnt + 1 if (agl[k] > 2.0 or gsz[k] > 30) else 0
            if cnt >= 2 * hz: stato = True; in_volo[k - cnt + 1:k] = True; cnt = 0
        else:
            cnt = cnt + 1 if (agl[k] < 1.0 and gsz[k] < 5) else 0
            if cnt >= 5 * hz: stato = False; in_volo[k - cnt + 1:k] = False; cnt = 0
        in_volo[k] = stato or in_volo[k]
    fase = np.full(len(tb), "a terra", dtype=object)
    fase[in_volo & (vz_s > 1.0)] = "salita"
    fase[in_volo & (vz_s < -1.0)] = "discesa"
    fase[in_volo & (np.abs(vz_s) <= 1.0)] = "crociera"
    if gs_ok.any():
        fase[in_volo & gs_ok & (gs_b < 15) & (np.abs(vz_s) <= 1.0)] = "hovering"

    # decolli e atterraggi
    tr = np.diff(in_volo.astype(int))
    decolli, atterraggi = list(np.where(tr == 1)[0] + 1), list(np.where(tr == -1)[0] + 1)
    atterr_info = []
    for k in atterraggi:
        w = slice(max(0, k - int(3 * hz)), min(len(tb), k + int(1 * hz)))
        atterr_info.append({"t": float(tb[k]), "vz_contatto": float(np.nanmin(vz_s[w])),
                            "g_max": float(np.nanmax(gmag[w])) if np.isfinite(gmag[w]).any() else None})

    # statistiche
    dist = 0.0
    if np.isfinite(lat_b).sum() > 2:
        m = np.isfinite(lat_b) & np.isfinite(lon_b)
        d = haversine(lat_b[m][:-1], lon_b[m][:-1], lat_b[m][1:], lon_b[m][1:])
        dist = float(np.sum(d[d < 200]))
    durata_volo = float(np.sum(in_volo) * dtb)
    stats = {
        "file": os.path.basename(path), "durata_file_s": float(t[-1] - t[0]), "durata_volo_s": durata_volo,
        "fonte_accelerometro": fonte or "nessuna", "gps": bool(ha_gps), "decolli": len(decolli), "atterraggi": len(atterraggi),
        "distanza_km": dist / 1000, "gs_max_kmh": float(np.nanmax(gs_b)) if gs_ok.any() else None,
        "quota_max_m": float(np.nanmax(h)), "quota_max_sopra_decollo_m": float(np.nanmax(agl)),
        "vz_max_salita_ms": float(np.nanmax(vz_s)), "vz_max_discesa_ms": float(np.nanmin(vz_s)),
        "g_max": float(gmax_raw) if fonte else None, "g_min": float(gmin_raw) if fonte else None,
        "errore_baro_medio_m": float(np.nanmean(bias - np.nanmedian(bias[: int(10 * hz)]))) if ha_gps else None,
        "errore_baro_per_fase_m": {}, "secondi_baro_disturbato": float(dist_mask.sum() * dtb),
        "atterraggi_dettaglio": atterr_info, "eventi": [],
    }
    if ha_gps:
        b_rif = np.nanmedian(bias[: int(10 * hz)])          # riferimento: primi 10 s a terra (di solito rotore fermo)
        for f_ in ("a terra", "hovering", "salita", "crociera", "discesa"):
            m = fase == f_
            if m.sum() > hz * 3:
                stats["errore_baro_per_fase_m"][f_] = float(np.nanmedian(bias[m] - b_rif))
    # vibrazioni per fase (RMS di |a|-1 sui dati originali, se ad alta frequenza)
    if fonte:
        an = np.linalg.norm(A, axis=1)
        fase_orig = fase[np.clip(np.searchsorted(edges, t, side="right") - 1, 0, len(tb) - 1)]
        stats["vibrazioni_rms_g"] = {f_: float(np.sqrt(np.nanmean((an[fase_orig == f_] - 1) ** 2)))
                                    for f_ in ("a terra", "hovering", "salita", "crociera", "discesa") if (fase_orig == f_).sum() > 50}
    # eventi segnati e urti
    if ev is not None:
        for i in np.where(ev >= 1)[0]:
            if stats["eventi"] and t[i] - stats["eventi"][-1]["t"] < 2: continue
            stats["eventi"].append({"t": float(t[i]), "tipo": "evento" if ev[i] >= 2 else "urto",
                                    "lat": float(lat[i]) if lat is not None and np.isfinite(lat[i]) else None,
                                    "lon": float(lon[i]) if lon is not None and np.isfinite(lon[i]) else None})
    # vento stimato: in volo livellato a velocita' costante i vettori della velocita' al suolo stanno su un cerchio
    # centrato sul vento:  |Vg - W| = TAS   ->   vx^2+vy^2 = 2 Wx vx + 2 Wy vy + c   (minimi quadrati)
    stats["vento"] = None
    m = in_volo & np.isfinite(gs_b) & np.isfinite(trk_b) & (gs_b > 40) & (np.abs(vz_s) < 1.0)
    if m.sum() > hz * 60:
        tr_r = np.radians(trk_b[m]); g_ms = gs_b[m] / 3.6
        vx, vy = g_ms * np.sin(tr_r), g_ms * np.cos(tr_r)
        settori = np.unique((np.degrees(tr_r) // 45).astype(int) % 8)
        if len(settori) >= 6:                       # servono rotte in quasi tutte le direzioni (virate o circuiti)
            M = np.vstack([2 * vx, 2 * vy, np.ones(len(vx))]).T
            (wx, wy, cc), *_ = np.linalg.lstsq(M, vx * vx + vy * vy, rcond=None)
            W = math.hypot(wx, wy); verso = math.degrees(math.atan2(wx, wy)) % 360
            tas = math.sqrt(max(0.0, cc + W * W))
            stats["vento"] = {"intensita_kmh": W * 3.6, "nodi": W * 1.94384, "provenienza_deg": (verso + 180) % 360, "tas_kmh": tas * 3.6}

    # ora UTC assoluta (per GPX/KML)
    utc_b = None
    if gutc is not None and np.isfinite(gutc).any():
        k = np.where(np.isfinite(gutc))[0][0]
        utc_b = tb + (gutc[k] - t[k])

    return dict(nome=nome, head=head, rows=rows, t=t, tb=tb, baro=baro_i, gps=gps_b, h=h, vz=vz_s, bias=bias,
                dist=dist_mask, sig=sig_h, fase=fase, agl=agl, lat=lat_b, lon=lon_b, gs=gs_b, gmag=gmag,
                utc=utc_b, stats=stats, edges=edges)


# ---------------------------------------------------------------- uscite
def scrivi_csv_corretto(R, out):
    t, tb = R["t"], R["tb"]
    h = np.interp(t, tb, R["h"]); b = np.interp(t, tb, R["bias"]); v = np.interp(t, tb, R["vz"])
    fi = np.clip(np.searchsorted(R["edges"], t, side="right") - 1, 0, len(tb) - 1)
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(R["head"] + ["quota_corretta_m", "errore_baro_m", "vz_ms", "fase"])
        for i, row in enumerate(R["rows"]):
            w.writerow(row + [f"{h[i]:.1f}", f"{b[i]:.1f}", f"{v[i]:.2f}", R["fase"][fi[i]]])


def punti_traccia(R, ogni_s=1.0):
    step = max(1, int(round(ogni_s / (R["tb"][1] - R["tb"][0]))))
    out = []
    for k in range(0, len(R["tb"]), step):
        if np.isfinite(R["lat"][k]) and np.isfinite(R["lon"][k]):
            out.append((R["lat"][k], R["lon"][k], R["h"][k], R["utc"][k] if R["utc"] is not None else None))
    return out


def iso(u):
    return datetime.fromtimestamp(u, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def scrivi_gpx(R, out):
    p = punti_traccia(R)
    with open(out, "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n<gpx version="1.1" creator="analisi_volo.py" xmlns="http://www.topografix.com/GPX/1/1">\n')
        f.write(f"<trk><name>{R['nome']}</name><trkseg>\n")
        for la, lo, h, u in p:
            f.write(f'<trkpt lat="{la:.7f}" lon="{lo:.7f}"><ele>{h:.1f}</ele>' + (f"<time>{iso(u)}</time>" if u else "") + "</trkpt>\n")
        f.write("</trkseg></trk>\n</gpx>\n")
    return len(p)


def scrivi_kml(R, out):
    p = punti_traccia(R)
    coords = " ".join(f"{lo:.7f},{la:.7f},{h:.1f}" for la, lo, h, u in p)
    with open(out, "w", encoding="utf-8") as f:
        f.write(f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>{R['nome']}</name>
<Style id="t"><LineStyle><color>ff00a5ff</color><width>3</width></LineStyle><PolyStyle><color>4000a5ff</color></PolyStyle></Style>
<Placemark><name>Traccia (quota corretta)</name><styleUrl>#t</styleUrl><LineString><extrude>1</extrude><tessellate>1</tessellate><altitudeMode>absolute</altitudeMode>
<coordinates>{coords}</coordinates></LineString></Placemark>
""")
        for e in R["stats"]["eventi"]:
            if e["lat"] is not None:
                f.write(f"<Placemark><name>{e['tipo']} {e['t']:.0f}s</name><Point><coordinates>{e['lon']:.7f},{e['lat']:.7f},0</coordinates></Point></Placemark>\n")
        f.write("</Document></kml>\n")


def fmt_t(s):
    s = int(round(s)); return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}"


def scrivi_html(R, out):
    S = R["stats"]; tb = R["tb"]
    step = max(1, int(len(tb) / 6000))
    def L(a, d=1):
        return [None if not np.isfinite(x) else round(float(x), d) for x in a[::step]]
    data = {"t": L(tb, 1), "baro": L(R["baro"]), "gps": L(R["gps"]), "h": L(R["h"]), "bias": L(R["bias"] - np.nanmedian(R["bias"][: int(10 / (tb[1] - tb[0]))])),
            "vz": L(R["vz"], 2), "gs": L(R["gs"]), "g": L(R["gmag"], 2), "fase": list(R["fase"][::step]),
            "dist": [i for i, d in enumerate(R["dist"][::step]) if d]}
    track = [[round(float(la), 6), round(float(lo), 6), round(float(h), 0)] for la, lo, h, u in punti_traccia(R, 2.0)]
    righe = [("Durata del file", fmt_t(S["durata_file_s"])), ("Tempo in volo", fmt_t(S["durata_volo_s"])),
             ("Decolli / atterraggi", f"{S['decolli']} / {S['atterraggi']}"),
             ("Distanza", f"{S['distanza_km']:.1f} km" if S["gps"] else "– (senza GPS)"),
             ("Velocità al suolo max", f"{S['gs_max_kmh']:.0f} km/h" if S["gs_max_kmh"] else "–"),
             ("Quota max (corretta)", f"{S['quota_max_m']:.0f} m  ·  {S['quota_max_sopra_decollo_m']:.0f} m sopra il decollo"),
             ("Variometro max", f"+{S['vz_max_salita_ms']:.1f} / {S['vz_max_discesa_ms']:.1f} m/s"),
             ("Fattore di carico", f"{S['g_min']:.2f} – {S['g_max']:.2f} g ({S['fonte_accelerometro']})" if S["g_max"] else "–"),
             ("Barometro disturbato", f"{S['secondi_baro_disturbato']:.0f} s di salti non confermati dall'accelerometro")]
    if S["vento"]:
        righe.append(("Vento stimato", f"da {S['vento']['provenienza_deg']:.0f}° a {S['vento']['intensita_kmh']:.0f} km/h ({S['vento']['nodi']:.0f} nodi) · velocità all'aria circa {S['vento']['tas_kmh']:.0f} km/h"))
    tab = "".join(f"<tr><td>{a}</td><td>{b}</td></tr>" for a, b in righe)
    fasi = "".join(f"<tr><td>{k}</td><td>{v:+.1f} m</td></tr>" for k, v in S["errore_baro_per_fase_m"].items()) or "<tr><td colspan=2>Serve il GPS</td></tr>"
    vib = "".join(f"<tr><td>{k}</td><td>{v:.3f} g</td></tr>" for k, v in S.get("vibrazioni_rms_g", {}).items()) or "<tr><td colspan=2>–</td></tr>"
    att = "".join(f"<tr><td>{fmt_t(a['t'])}</td><td>{a['vz_contatto']:.1f} m/s</td><td>{(str(round(a['g_max'],2))+' g') if a['g_max'] else '–'}</td><td>{'DURO' if a['vz_contatto'] < -1.5 or (a['g_max'] or 0) > 2 else 'ok'}</td></tr>" for a in S["atterraggi_dettaglio"]) or "<tr><td colspan=4>Nessun atterraggio nel file</td></tr>"
    evs = "".join(f"<tr><td>{fmt_t(e['t'])}</td><td>{e['tipo']}</td><td>{'%.5f, %.5f' % (e['lat'], e['lon']) if e['lat'] else '–'}</td></tr>" for e in S["eventi"]) or "<tr><td colspan=3>Nessuno</td></tr>"
    nota = ("La quota corretta unisce barometro, GPS e accelerometro: lo sfasamento del barometro (rotore, velocità, porte) viene stimato "
            "confrontandolo con il GPS e tolto. I salti di pressione non confermati dall'accelerometro sono segnati in rosso.") if S["gps"] else \
           ("Il file non ha il GPS: la quota è il barometro ripulito con l'accelerometro, ma lo sfasamento del rotore non si può togliere. "
            "Attiva il GPS nell'app durante la registrazione.")
    html = f"""<!DOCTYPE html><html lang="it"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Analisi {R['nome']}</title>
<link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/leaflet/1.9.4/leaflet.min.css">
<script src="https://cdnjs.cloudflare.com/ajax/libs/leaflet/1.9.4/leaflet.min.js"></script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/plotly.js/2.35.2/plotly.min.js"></script>
<style>body{{font-family:system-ui,sans-serif;margin:0;padding:16px;max-width:980px;margin:auto;color:#14181f}}h1{{font-size:24px}}h2{{font-size:17px;margin-top:28px}}
table{{border-collapse:collapse;width:100%;font-size:14px}}td{{padding:6px 8px;border-bottom:1px solid #e4e7ec}}td:first-child{{color:#555;width:45%}}
#map{{height:380px;border-radius:12px}}.p{{height:300px}}.n{{background:#eef4ff;border-radius:10px;padding:10px 12px;font-size:14px}}</style></head><body>
<h1>Analisi del volo · {R['nome']}</h1><p class="n">{nota}</p>
<h2>Riepilogo</h2><table>{tab}</table>
<h2>Traccia</h2><div id="map"></div>
<h2>Quota: barometro, GPS e quota corretta</h2><div id="p1" class="p"></div>
<h2>Sfasamento del barometro (rispetto ai primi 10 s a terra)</h2><div id="p2" class="p"></div>
<table>{fasi}</table>
<h2>Variometro e velocità al suolo</h2><div id="p3" class="p"></div>
<h2>Fattore di carico</h2><div id="p4" class="p"></div>
<h2>Atterraggi</h2><table><tr><td>Ora</td><td>Velocità verticale al contatto</td><td>g max</td><td></td></tr>{att}</table>
<h2>Vibrazioni per fase (RMS)</h2><table>{vib}</table>
<h2>Eventi segnati e urti</h2><table><tr><td>Ora dal via</td><td>Tipo</td><td>Posizione</td></tr>{evs}</table>
<p style="font-size:12px;color:#777">Strumento di misura, non certificato per il volo. Creato da analisi_volo.py.</p>
<script>
const D={json.dumps(data)},T={json.dumps(track)},E={json.dumps(S["eventi"])};
const lay=(y)=>({{margin:{{l:50,r:10,t:10,b:40}},xaxis:{{title:'secondi'}},yaxis:{{title:y}},legend:{{orientation:'h'}}}});
const dx=D.dist.map(i=>D.t[i]),dy=D.dist.map(i=>D.baro[i]);
Plotly.newPlot('p1',[{{x:D.t,y:D.baro,name:'Barometro',line:{{color:'#8a94a6',width:1}}}},{{x:D.t,y:D.gps,name:'GPS',mode:'markers',marker:{{size:3,color:'#30a46c'}}}},
 {{x:D.t,y:D.h,name:'Quota corretta',line:{{color:'#1a56c4',width:2.5}}}},{{x:dx,y:dy,name:'Barometro disturbato',mode:'markers',marker:{{size:4,color:'#e5484d'}}}}],lay('m'),{{responsive:true}});
Plotly.newPlot('p2',[{{x:D.t,y:D.bias,name:'Errore barometro',line:{{color:'#e5484d'}}}}],lay('m'),{{responsive:true}});
Plotly.newPlot('p3',[{{x:D.t,y:D.vz,name:'Variometro m/s',line:{{color:'#1a56c4'}}}},{{x:D.t,y:D.gs,name:'Velocità km/h',yaxis:'y2',line:{{color:'#f5a524'}}}}],
 Object.assign(lay('m/s'),{{yaxis2:{{title:'km/h',overlaying:'y',side:'right'}}}}),{{responsive:true}});
Plotly.newPlot('p4',[{{x:D.t,y:D.g,name:'g',line:{{color:'#7a5af8'}}}}],lay('g'),{{responsive:true}});
if(T.length){{const m=L.map('map');L.tileLayer('https://{{s}}.tile.openstreetmap.org/{{z}}/{{x}}/{{y}}.png',{{attribution:'© OpenStreetMap'}}).addTo(m);
 const pl=L.polyline(T.map(p=>[p[0],p[1]]),{{color:'#1a56c4',weight:3}}).addTo(m);m.fitBounds(pl.getBounds());
 L.circleMarker([T[0][0],T[0][1]],{{radius:7,color:'#30a46c'}}).addTo(m).bindPopup('Partenza');
 E.filter(e=>e.lat).forEach(e=>L.circleMarker([e.lat,e.lon],{{radius:6,color:e.tipo=='evento'?'#7a5af8':'#e5484d'}}).addTo(m).bindPopup(e.tipo+' '+Math.round(e.t)+' s'));}}
else document.getElementById('map').outerHTML='<p>Nessuna posizione GPS nel file.</p>';
</script></body></html>"""
    with open(out, "w", encoding="utf-8") as f:
        f.write(html)


def main():
    ap = argparse.ArgumentParser(description="Analisi dopo il volo del Datalogger 9 assi")
    ap.add_argument("csv", nargs="+", help="uno o piu' file CSV")
    ap.add_argument("--qnh", type=float, default=1013.25, help="QNH in hPa (predefinito 1013.25)")
    ap.add_argument("--sigma-gps", type=float, default=8.0, help="incertezza verticale del GPS in metri (predefinita 8)")
    a = ap.parse_args()
    for p in a.csv:
        print(f"\n== {p}")
        R = analizza(p, a.qnh, a.sigma_gps)
        base = os.path.splitext(p)[0]
        scrivi_csv_corretto(R, base + "_corretto.csv")
        scrivi_html(R, base + "_analisi.html")
        n = 0
        if np.isfinite(R["lat"]).any():
            n = scrivi_gpx(R, base + ".gpx"); scrivi_kml(R, base + ".kml")
        S = R["stats"]
        print(f"  tempo in volo {fmt_t(S['durata_volo_s'])}, decolli {S['decolli']}, atterraggi {S['atterraggi']}, GPS: {'si' if S['gps'] else 'no'}")
        for k, v in S["errore_baro_per_fase_m"].items():
            print(f"  sfasamento barometro in {k}: {v:+.1f} m")
        print(f"  creati: {base}_analisi.html, {base}_corretto.csv" + (f", {base}.gpx, {base}.kml ({n} punti)" if n else ""))


if __name__ == "__main__":
    main()
