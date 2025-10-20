# Zusammenfassung P5

Das hier ist ne Sammlung meiner Notizen und Zusammenfassungen zum Praktikum. Die Versuche die durchgeführt wurden sind:

- P525: Nukleare Elektronik (_verpflichtend_)
- P527: Nachweis der Paritätsverletzung ...
- P529: Dosimetrie 
- P520: Halbleiterdetektor (_Doppelversuch_)


Wir gehen die einzelnen Versuche mit Literaturhinweisen durch und gebe zu jedem Versuch einige insights die mir geholfen hätten. Zur Prozessoptimierung gebe ich die Codes und die Datenformate mit an, das macht dann die Kontrolle und den Vergleich der Ergebnisse leichter. 


_Addendum: Zusätzlich  zu den Protokollen geben wir hier das LaTeX-Template dazu, falls Elemente daraus übernommen werden wollen_

-----

-----

### Versuch P525: Nukleare Elektronik

**Literatur**

- William R Leo. Techniques for Nuclear and Particle Physics Experiments: A How-to Approach. eng. 2nd Revised Edition 1994. Springer, 2012. 
- Stefaan. Tavernier. Experimental Techniques in Nuclear and Particle Physics. eng. 1st ed. 2010. Berlin, Heidelberg: Springer Nature, 2010. 
- Glenn F. Knoll. Radiation detection and measurement. eng. 4. ed. Hoboken, NJ: Wiley, 2010.
- Hermann Kolanoski and Norbert Wermes. Particle Detectors: Fundamentals and Applications. eng. 1st ed. Oxford:
Oxford University Press, 2020.


_Anmerkung:_ Der Wermes ist von allen das beste Buch. Der Tavernier ist das Schlechteste.
Leo ist alt und Knoll ist sehr lang, dafür aber sehr hochwertig. Falls gewünscht kann mein 'Physics of Particle Detectors'- Mitschrieb genutzt werden, da die Inhalte aller dieser Bücher auf das Wesentliche runtergebrochen wurden mit Zitationen zu weiteren Büchern und Papern.


**Abfrage**

- _Funktionsweise des Experiments:_ 
    - Was sind die einzelnen Bauteile des Koinzidenzkreises? 
    - Ungefähr: Wie funktionieren die Bauteile?
    - Warum messen wir mit Koinzidenzkreisen?
    - Was genau wollen wird getan?
    - Was für Detektoren werden genutzt?

- _Radioaktive Quellen:_
    - Welche Quellen nutzen wir und wie sehen die dominanten Zerfallskanäle aus?
    - Wieso kann man das System mit der Natriumquelle einstellen und Kalibrieren?
    - Optional: Gibt es andere Quellen die sinnig wären?


- _Praxisnahe Fragen:_
    - Was ist das Fast-Signal, was ist das Slow-Signal. Wie kommen die zustande?
    - Wofür werden die Signale im Kreis genutzt?
    - Was bring die TDC-Messung?
    - Elektronik-Fragen: Muss nicht so unfassbar tief kommen, bekannt sollte sein, warum die MCA-Messung Spektroskopie erlaubt.
    - Szintillator-Theorie: War nicht gewünscht, Photoeffekt und Erzeugung von Elektronen-Loch Paaren in anorganischen Szintillatoren sollten trotzdem bekannt sein.


**Aufgaben**

_Anmerkung: Eine Sammlung meiner Vorbereitungen - inklusive erwarteter Signalformen ist entweder im Sciebo-Ordner oder in Papier bei mir verfügbar_

1. Einstellung des Slow-Koinzidenzkreises
    - PMT-Pulse: 
        - Oszilloskop-Bilder + Diskussion (siehe Bericht)
        - Warnung: Falls nicht angegeben bitte einmal shaping times des Amplifier testen. Hier muss _ballistic deficit_ verhindert werden, um systematics klein zu halten.
    - Triggerschwellensetzung SCA: 
        - Oszilloskop-Bilder von Signalformen
        -  Delay-Einstellung für Koinzidenz beider Signalzweige eines Slow-Channels
        - Spektrenmessung für Detektor für Barium und Natrium
            - Gain des Verstärkers über Spekten einstellen (511 keV Linie bei Na sehr leicht zu erkennen, 81 keV Linie bei Ba nicht ganz so einfach)
            - Bei der Identifikation der Linien vorsichtig sein - das kann die Energiekalibrierung kaputt machen
            - Energiekalibrierung für den Detektor-> MCA zu Energien über linearen Fit (siehe Remarks zur Detektor resolution).
            - Intermediate Einstellung des SCA Fensters (wird später geändert, brauchen wir für die Zeitkalibrierung später)
        - Koinzidenzeinstellung
             - _Anmerkung: Die Koinzidenz muss später kontrolliert werden. Sie geht meistens flöten oder verrutscht. Beim Ersten einstellen muss es nicht exakt perfekt sein. Das kann bei der Kontrolle gemacht werden_

2. Einstellung des Fast-Koinzidenzkreises
    - Oszilloskopieren  der Fast-Signale vs Slow-Signale-> Unterschied Dynode vs. Anoden-Signal. 
    
        **Warnung**: stellt vor Ort sicher, dass die Zeitauflösung erlaubt die Anstiegzeit des Fast-Signals zu messen.
    - EInstellen der CFD-Schwelle zur Rauschminimierung. Technically war fitten hier nicht nötig, da der Teil nicht kalibriert werden muss. Stilfrage, ob man sich mehr Arbeit macht als nötig.

    - Fast und Slow-Koinzidenz einstellen/kontrollieren

3. TDC-Kalibrierung
    - Nutze Natrium Quelle und miss Kurve für verschiedene Delay times
    - Linear fit gibt Zeitkalibrierung wird wichtig für Lebensdauermessung
4. Lebensdauermessung
    - Hier idealerweise Faltung, sonst gecutteten Bereich nehmen, um Zerfallsgesetz zu fitten. Oder falls motiviert genug: Innovativere Mittel. Ich hatte damals schon auf die Faltung keinen Bock.



**Allgemeine Remarks**

- Für Spektren sind $\chi^{2}_{\text{red}}$ und ähnliche Maße wirklich beschissen. Es ist sehr leicht die Datenpunkte so zu cutten, dass auch für nen katastrophalen Fit ein goodness of fit test einen guten Fit bescheinigt
- Wir haben einen just-the-tip fit benutzt mit Gaussian characteristic weil simple. Hier ne Skizze wie es besser geht:

    1. Die Line shape eines radiativen/ Auger-Übergangs ist monochromastich und hat eine gaussche Signatur mit $\sigma\leftrightarrow$ Detektorresolution
    2. Der Szintillator hat nach der Compton-Edge noch einen Bereich mit multiple Compton scattering, wobei Energie verloren gehen kann. Dadurch ist es angemessener das Profil über eine _Crystal Ball-function_ zu modellieren (Gaiser, 1982 https://www.slac.stanford.edu/cgi-bin/getdoc/slac-r-255.pdf, Appendix F; sowie Mudhole, 1973, Nuclear Instruments and Methods, Vol 116, Issue 2, 401-403)
    3. Die Diskrimatorrausch-Komponente kann mit einer error-function approximiert werden, da sie über den Wertebereich konstant ist.
    4. Die Compton-Edge kann gefittet werden über eine Faltung der Klein-Nishina-Formel und einem gaussian für die Energieauflösung (da gibt es ein preprint für aber das ist bullshit weil der Formelsatz schon echt mies ist)
    5. Escape-Peaks (sofern vorhanden) sollten theoretisch über dasselbe modell fitbar sein wie der Photopeak.



**Anmerkungen zu den Spektren**

1. $^{22}\text{Na}$ zerfällt über $\beta^{+}$ Zerfälle, so dass zwei antiparallele Photonenpaare emittiert werden. Im Allgemeinen geht der Decay dann in den $\text{Ne}^{2*}$ über, was ne zweite Relaxation mit ner Linie bei 1275 keV erzeugt. (H. Daniel,Die formen der β-spektren von Na22, Na24 und P32, 1958)
2. Der attenuation coefficient eines NaI- Kristalls liegt bei der 1275 keV bei ~ 5.086E-02 cm²/g (Berger, et al., XCOM), was eine attenuation length (1/e threshold für Absorptionswahrscheinlichkeit) von ~ 4 cm. Der Szintillator ist kleiner, sodass ein erheblicher Beitrag zum Comptonkontinuum zu erwarten ist.