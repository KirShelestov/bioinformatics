# Домашнее задание 5

Шелестов Кирилл, группа 23213. 05.12.2026.

Получены модели белка в RoseTTAFold2 и AlphaFold2 через Google Colab. Для их сравнения использован jCE на сайте RCSB PDB. RMSD составил 3,11 Å для 88 из 100 остатков, TM-score 0,63.

## Исходные данные

Последовательность длиной 100 аминокислот сохранена в [sequence.fasta](data/sequence.fasta):

```text
MVSQVLQLLRQGVWAALTGGWYHDPEQSKFTNSCHLYLWLFLLLLPLALHLAFPPNAIIVFFYCSAVTIFFTIIKLVSYRLHLMFDKGEVIQQKPSRKEE
```

Использованы ноутбуки [RoseTTAFold2](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/RoseTTAFold2.ipynb) и [AlphaFold2](https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb), [RCSB Pairwise Structure Alignment](https://www.rcsb.org/alignment) и PyMOL 2.5.0.

## Предсказание структуры

Оба расчета выполнены в Google Colab на GPU. Ноутбуки с сохраненными выводами находятся в [notebooks](notebooks), исходные скачанные ноутбуки и архивы результатов в [colab_results](colab_results).

| Параметр | RoseTTAFold2 | AlphaFold2 |
| --- | --- | --- |
| Веса | RF2_apr23 | alphafold2_ptm, модели 1-5 |
| Число моделей | 1 | 5 |
| Seed | 0 | 0 |
| Число рециклов | 6 | 3 |
| MSA | MMseqs2 | MMseqs2, UniRef + environmental |
| Размер основной MSA | max_msa = 256 | max_seq = 512 |
| Шаблоны | Нет | Нет |
| Выбранная модель | rf2_seed0_00_pred.pdb | rank_001, model_4 |
| Средний pLDDT выбранной модели | 77,34 | 82,30 |

В AlphaFold2 выбрана первая модель в рейтинге по pLDDT. Выполнены все пять предсказаний; они сохранены в полном каталоге результатов. Релаксация Amber отключена.

Для запуска RoseTTAFold2 потребовалась настройка совместимого окружения: runtime 2026.07, Python 3.12.13, PyTorch 2.4.0+cu124 и DGL 2.4.0+cu124. GPU Tesla T4 прошел проверку DGL CUDA. Веса RF2_apr23 загружены из официального архива и проверены по SHA256. Эти изменения касаются установки и загрузки весов; параметры предсказания сохранены. Выводы проверки и расчета находятся в ноутбуке, сведения об исправлении в [colab_dependency_fix.json](logs/colab_dependency_fix.json).

Основные файлы: [RoseTTAFold2.pdb](predictions/RoseTTAFold2.pdb) и [AlphaFold2.pdb](predictions/AlphaFold2.pdb). В каждом одна цепь A длиной 100 остатков. Полная выдача находится в соответствующих подкаталогах [predictions](predictions).

## Парное выравнивание jCE

Оба PDB загружены в веб-интерфейс RCSB. Выбран Alignment Method: jCE, Chain A для обеих структур. Модели мономерные и соответствуют Assembly 1. Для загруженных файлов отдельного поля Assembly в интерфейсе нет.

| Показатель RCSB | Результат |
| --- | --- |
| RMSD | 3,11 Å |
| TM-score | 0,63 |
| Число выровненных пар Cα | 88 |
| Покрытие каждой модели | 88% |
| Идентичность в структурном выравнивании | 91% |

| Остатки RoseTTAFold2 | Остатки AlphaFold2 |
| --- | --- |
| 3-16 | 3-16 |
| 19-26 | 17-24 |
| 27-92 | 27-92 |

Хотя исходные последовательности одинаковые, jCE строит структурное выравнивание. На участке около N-концевой петли он сопоставил разные номера остатков и добавил пропуски. Поэтому идентичность в его выдаче составляет 91%, а не 100%.

Полный ответ сервиса, запросы, HTTP-лог, структуры BCIF и таблицы сохранены в [alignment](alignment). Файлы команды Export / Download All находятся в [rcsb_export](alignment/rcsb_export): структуры mmCIF, FASTA и матрицы преобразования. Снимки [параметров](visualization/rcsb_jce_inputs.png) и [результата](visualization/rcsb_jce_result.png) также сохранены.

Независимая оптимальная подгонка тех же 88 пар дает RMSD 3,106 Å. При применении выгруженной матрицы RCSB получается 3,110 Å, что согласуется с выдачей сервиса. В [общем PDB](alignment/jce_superposed.pdb) и PyMOL использована матрица RCSB без повторного совмещения.

## Визуализация и выводы

Сессия PyMOL: [jce_alignment.pse](visualization/jce_alignment.pse). RoseTTAFold2 окрашен оранжевым, AlphaFold2 синим. В общей визуализации используются цепи A и B; цепь AlphaFold2 переименована в B только для различения моделей.

![Наложение моделей после jCE](visualization/jce_overlay_front.png)

Дополнительно сохранены [вид сбоку](visualization/jce_overlay_side.png) и [график pLDDT и расстояний Cα](visualization/confidence_and_distance.png).

Обе модели имеют три основных альфа-спиральных участка. По назначению вторичной структуры в PyMOL первые два совпадают по границам: 2-18 и 29-52. Третий начинается с остатка 57, но заканчивается на 86 в RoseTTAFold2 и на 90 в AlphaFold2.

Лучше всего совмещается центральная часть и большая часть третьей спирали. Для одинаковых позиций 61-80 среднее расстояние между Cα после jCE составляет 0,89 Å. Для позиций 41-60 оно равно 1,56 Å. Больше расходятся N-концевая спираль и C-концевой хвост: для позиций 81-100 среднее расстояние равно 6,31 Å, максимальное 14,85 Å.

Модели сходны по общей спиральной организации, но отличаются положением концевых участков. AlphaFold2 имеет более высокий средний pLDDT. Сравнение двух предсказаний без экспериментальной структуры не позволяет определить, какое из них точнее.

Краткий отчет: [report.pdf](report.pdf). Повторный анализ описан в [REPRODUCE.txt](REPRODUCE.txt).
