# STP — Projekty

Projekty realizowane w ramach przedmiotu **Sterowanie Procesami** (semestr 26L).

**Autor:** Mateusz Bąba

---

## Zawartość projektów

### Projekt I — Sterowanie w przestrzeni stanu i obserwacja stanu
*   **Obiekt:** Niestabilny proces ciągły 4. rzędu opisany transmitancją operatorową.
*   **Zakres:**
    *   Wyznaczenie reprezentacji w przestrzeni stanu i implementacja w *Simulinku*.
    *   Projekt regulatora ze sprzężeniem od stanu przy użyciu metody lokowania biegunów.
    *   Projekt i wdrożenie pełnowymiarowego obserwatora stanu (Luenbergera).
    *   Rozszerzenie układu o akcję całkującą (śledzenie wartości zadanej bez uchybu ustalonego).
    *   Analiza odporności układu na błędy modelowania.

### Projekt II — Cyfrowe algorytmy regulacji: PID, DMC oraz GPC
*   **Obiekt:** Proces 2. rzędu z dużym opóźnieniem transportowym.
*   **Zakres:**
    *   Dyskretyzacja obiektu (ZOH) i wyprowadzenie dyskretnego równania różnicowego.
    *   Zaprojektowanie i strojenie cyfrowego regulatora PID metodą Zieglera-Nicholsa.
    *   Implementacja i strojenie algorytmów predykcyjnych.
    *   Porównanie jakości regulacji przy skokach wartości zadanej oraz przy nagłym zakłóceniu niemierzalnym na wyjściu.
    *   Analiza i wyznaczenie obszarów stabilności dla regulatorów PID, DMC oraz GPC.
