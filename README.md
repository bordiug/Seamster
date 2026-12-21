# Seamster

Браузерный разделитель 3D-моделей на цветовые области по впадинам (cavity) для многоцветной печати. Один файл, Three.js, без сборщика.

- `index.html` — собранная программа (v0.7). Открывается локально или через GitHub Pages.
- `src/core.js` — алгоритмы без DOM (weld, топология, метрики cavity, BVH, сегментация, live-wire).
- `src/template.html` — интерфейс. `python3 src/build.py` вклеивает core в шаблон и пишет `index.html`.

Статус: прототип. Экспорт 3MF (`paint_color`) прочитан скриптами, но в Bambu Studio ещё не проверен.
