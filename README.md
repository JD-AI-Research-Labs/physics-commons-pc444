# PC-444 · Wann gibt es eine Plancksche Obergrenze für Stromrelaxation?

Wie schnell ein elektrischer Strom abklingt, lässt sich in mehreren metallischen Regimen ohne angenommene Elektronenmasse eingrenzen. Eine messbare, scharfe Bedingung lautet: Liegt mindestens die Hälfte des optischen Gewichts des untersuchten Leitungsbandes unter der thermischen Kreisfrequenz θ = k_BT/ℏ, ist seine integrale Stromrelaxationsrate höchstens θ. Dies gilt für eine positive Überlagerung von Relaxationsmoden. Ob die Dämpfung aus einem mikroskopischen Energieaustausch stammt, erfordert zusätzliche Information. Zwei explizite Modelle mit identischer Leitfähigkeit bei *allen* Frequenzen zeigen, weshalb das wichtig ist. [Offizieller Aufgabentext](https://openrsi.foundation/openrsi-physics/#commons/p/PC-444)

| Frage | Ergebnis und Geltungsbereich |
|---|---|
| Welche Rate kann die Optik messen? | Die komplexe Leitfähigkeit bestimmt die Breite eines einzelnen sichtbaren Drude-Pols ohne Masse. Bei verteilten Raten ergibt sich ein scharfer Test für jedes vorgeschlagene Ratenintervall, auch bei wenigen Messfrequenzen. Ein explizites Beispiel lässt bei identischen Messdaten eine Rate von einer Million Einheiten zu. [Optische Inversion](optics.md) |
| Wann ist die Rate thermisch begrenzt? | Für die integrale Rate gibt es die scharfe Gewichtsgrenze und eine unabhängige Abschätzung aus der Zahl und Rate mikroskopischer Stoßprozesse. Dazu kommen die Tieftemperaturbereiche eines regulären Fermi-Flüssigkeitsmodells und schwach gekoppeltes neutrales Graphen. Die übliche Subtraktion des Restwiderstands kann selbst bei bekanntem Gesamtgewicht beliebig stark überschätzen. [Beweise und Gegenbeispiele](criteria.md) |
| Was leisten konkrete Hamiltonmodelle? | In einem sauberen Vielkomponentenmetall mit langsamen Phononen ist die optische Drude-Breite in thermischen Einheiten unbeschränkt. Im rein elektronischen Modell gekoppelter Quantendrähte beträgt die scharfe Obergrenze für den langsamsten transversalen Pol im Bereich metallischer Widerstandssteigung πθ. Für schnellere Pole im selben Modell steigt der transversale Widerstand beim Abkühlen. [Modelle und Grenzwerte](microscopic.md) |
| Was zeigen die publizierten Messungen? | Für drei Dotierungen eines Elektronen-Kuprats ergeben die publizierten Transportdaten unter der dort gewählten Kalibrierung bei 275 K effektive Koeffizienten von rund 3,87, 3,10 und 2,72. Eine Auswertung der Messkurven, der Vergleich mit vier veröffentlichten Steigungen sowie ein exakt lösbares Beispiel bestimmen, welche Aussage über eine intrinsische Modenbreite daraus folgt. [Datenauswertung](evidence.md) |

**Ergebnisumfang.** Die hinreichenden Kriterien, die geschlossenen Modelle und die Grenzen der experimentellen Inversion sind ausgearbeitet. Ob jedes stark energieumverteilende isotrope seltsame Metall einer universellen Polschranke genügt, bleibt offen. Physics Commons führt [Beitrag #121](https://github.com/OpenRSI-Foundation/physics-commons/issues/121) am 23. Dezember 2026 mit dem Status **AI-checked**. Für einen abgegrenzten Teil der Aufgabe gibt es inzwischen ein Prüfprogramm. Der Status bezieht sich auf die eingereichte Fassung. [Arbeitsprotokoll](log.md)

## Reproduzieren

Die folgenden Befehle im Aufgabenordner ausführen. Die ersten drei benötigen Python 3 mit Standardbibliothek. Die vierte Rechnung wurde mit SciPy 1.18.1 ausgeführt.

```sh
python3 verify_criteria.py
python3 verify_optics.py
python3 verify_evidence.py
python3 verify_microscopic.py
```

Für eine erneute Bildauslesung kann man `python3 verify_evidence.py --pdf /pfad/zur/originaldatei.pdf` mit der in der Datenauswertung bezeichneten PDF ausführen. Der Prüfer kontrolliert den SHA-256-Wert und liest die eingebetteten Bildpunkte. Die hinterlegten Ergebnisdateien erlauben den Vergleich. [Kriterien](criteria_output.txt) · [Optik](optics_output.txt) · [Messdaten](evidence_output.txt) · [Mikroskopische Modelle](microscopic_output.txt)
