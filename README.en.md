# DNA Research Comparison

*Suomeksi: [README.md](README.md).*

Reads your 23andMe raw data, compares it with public research databases and
shows, between updates, what has changed in your hits. Everything happens on
your own computer.

**This is not a medical diagnosis.** Confirm a serious finding with a clinical
genetic test, and do not change any medication without talking to a doctor.

## Usage

You need Python 3.9 or newer. There are no dependencies to install.

```bash
git clone https://github.com/turso-otus/dnascan.git
cd dnascan
python3 -m dnascan --lang en
```

Without git: download **Code → Download ZIP** from GitHub, unzip it and run the
last command in the unzipped directory.

The app opens in your browser at `http://127.0.0.1:8765/`.

1. Download the raw data from your 23andMe account (Settings → 23andMe Data →
   Download raw data), unzip it and choose the text file with the button
   **Choose raw data file**.
2. Press **Update sources**. The first run downloads about 550 MB and sets the
   baseline.
3. Press **Update sources** again later. The **New** tab shows the hits that
   have appeared, changed or gone. **Mark as seen** clears the list.

Options: `--port 8766` changes the port, `--data <directory>` the place where
everything is stored (default `./data`), and `--no-browser` does not open the
browser.

**Language.** The interface is in Finnish and English. Switch with the **FI**
and **EN** buttons in the top right corner; the browser remembers the choice.
The first time, the page is in Finnish if Finnish is among your browser's
languages, and in English otherwise. `--lang en` or `--lang fi` opens the app
directly in that language.

## Privacy

- Your DNA file and the results are stored only in the file `data/dnascan.db`.
- The only things fetched from the network are the public databases, as whole
  files from fixed addresses. Nothing from your data is added to the requests.
- The server listens only on 127.0.0.1 and refuses requests that come from
  another website.
- When you open a hit's source link (ClinVar, GWAS Catalog, PubMed, CPIC), your
  browser fetches that page, and the site sees which variant you looked at. The
  app itself does not send this anywhere.
- The app has no login. Other users of the same computer can open it while it
  is running.
- To remove everything, delete the directory `data/`.

## Sources

| Tab | Source | What is shown | Licence |
|---|---|---|---|
| Health | [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | Pathogenic, drug response and risk factor classifications of which you have at least one copy | Public domain |
| Research associations | [GWAS Catalog](https://www.ebi.ac.uk/gwas/) | Associations where p ≤ 5e-8 and you have the risk allele | CC0 |
| Medicines | [CPIC](https://cpicpgx.org/) | Drug-gene alleles worked out from the raw data, and recommendations for the genes where a variant was seen | CC0 |
| Medicines | [ClinPGx](https://www.clinpgx.org/) | Drug response annotations for single markers | CC BY-SA 4.0 |

The file ClinPGx offers for download is dated 5 July 2025, so in practice new
findings in the medicines section come from CPIC.

## How to read the cards

Every card has a sentence that explains the hit, and two separate scales.

- **Certainty** says how sure it is that the association is real: the p-value
  for research associations, the review status (stars) in ClinVar, and the
  evidence level or the strength of the recommendation for medicines.
- **Effect** says how large a difference the allele went with in the study. It
  is shown only for research associations. A very certain association can have
  a negligible effect, and an association does not prove that the allele causes
  the difference.

The size classes of the effect are the app's own, not the source's:

| Class | Odds ratio (distance from one) | Change in standard deviations |
|---|---|---|
| Very small | under 1.1 | under 0.05 |
| Small | under 1.5 | under 0.2 |
| Moderate | under 3 | under 0.5 |
| Large | 3 or more | 0.5 or more |

Most studies report the effect in a unit that the GWAS Catalog does not give.
The card then shows the direction and the number but says the size "cannot be
graded". If the source does not give the direction either, the card says so and
does not guess. This is how the app reads the number:

- **Odds ratio** only when the number has a numeric confidence interval with
  both ends above zero. Without an interval the card shows the number but no
  direction and no size.
- **Z-score** is a test statistic that describes certainty. The card takes the
  direction from it but not the size.
- **Percentages of a standard deviation** ("% SD") are shown as they are and
  not graded.
- For an odds ratio the card says "roughly 20% higher" when the odds ratio is
  under 1.5. For larger ones it says "at most about", because an odds ratio
  overstates the change in probability the more, the more common the trait is.

The sentence names what the study measured. If that is something other than the
topic in the heading (for example the response to a treatment and not the
disease itself), the sentence gives the study's own name with the topic in
brackets.

The "effect allele" is the allele for which the study reports an effect. The
GWAS Catalog calls it the risk allele even when it lowers the likelihood.

**Names of traits and conditions.** In English the cards use the sources' own
English names as they are. In Finnish they come from a glossary,
`dnascan/traits_fi.tsv` (about 1,100 of the most common terms). The glossary
was made from the sources' whole public vocabulary, not from anyone's hits, and
nothing is sent anywhere to be translated. Claude wrote the Finnish names and
the English texts of the interface, and no medical professional has checked
them. The free text on the medicine cards comes from the sources in English.
You can correct the glossary by editing the file: the format is
`English<tab>Finnish<tab>lab|trait`.

**The measurement filter.** By default, Research associations shows diseases
and traits. The hits about concentrations of blood proteins, lipids and
metabolites (the majority of all hits) are behind the filter "Lab and concentration
measurements". The glossary marks each of its terms as a measurement or a
trait, in both languages. A term that is missing from the glossary is taken to
be a measurement from its name alone (for example "X measurement" or "amount of
X in blood"), so a measurement can turn up among the traits and the other way
round. A name with a clinical or behavioural word in it (for example "asthma
exacerbation measurement") stays among the traits. "All research associations"
shows both.

## States of the drug genes

The coverage table says, for each gene, what the result rests on:

| State | Meaning | Recommendation shown |
|---|---|---|
| Assessed | All the allele pairs that fit the data give the same result, and no defining position of any allele was left unmeasured | Yes |
| Partly assessed | The data showed a variant, but other alleles could not be excluded | Only for a result that differs from the usual, marked as uncertain |
| Assumed, not confirmed | No variants were seen at the measured positions, but not everything could be checked | No |
| Unclear | The data fits allele pairs that lead to different results | No |
| Cannot be assessed | The gene cannot be worked out from chip data | No |

Most genes are in the state "assumed". It does not mean the gene is normal, but
that the chip is not enough to establish it. A position that is missing from
the chip, or a failed measurement, looks exactly like the absence of a variant,
so the app gives no "standard dose" recommendations on the strength of an
assumption.

In recommendations that depend on two genes (for example CYP2C19 and CYP2D6), a
gene that could not be assessed is treated as untested. The card says which
gene is missing.

## What the app cannot see

- **False positives from the chip.** For rare variants, chip data is often
  wrong. A pathogenic hit is a reason to have it confirmed, not a result.
- **A deleted or duplicated gene.** The copy number of CYP2D6, CYP2C19 and
  other genes cannot be seen in chip data, so their result is "partly assessed"
  at most.
- **HLA genes** (for example HLA-B*57:01) stay in the state "cannot be
  assessed".
- **Missing positions.** The result for a drug gene holds only for the
  positions the chip measures. "Positions on chip" in the coverage table gives
  the count, and the alleles that could not be excluded are listed in the notes.
- **A milder result than the true one.** If you have a variant at a position
  the chip does not measure, a partly assessed result can look milder than it
  is. For example CYP2D6 can show as \*10/\*10 when the true result is \*4/\*4.
- **Phasing.** If two variants can be on the same chromosome or on different
  ones, and the two readings lead to different phenotypes, the gene is
  "unclear" and no recommendation is given.
- **Insertions and deletions.** 23andMe marks them with the letters I and D
  without saying which is the reference allele. A ClinVar hit is shown only
  when you have one of each (DI) and the rs number has exactly one insertion or
  deletion in ClinVar. Homozygous carriers and multiallelic positions are
  therefore missed.
- **23andMe's internal identifiers.** The CPIC and GWAS comparisons are made by
  rs number, so markers that begin with `i` are left out of them. The ClinVar
  comparison is made by position and covers them too.
- **The same position twice.** If the raw data has two markers at the same
  position, the ClinVar comparison uses the later one.
- **Strand in GWAS results.** If a study has reported the risk allele of an A/T
  or C/G marker from the opposite strand, the hit can be the wrong way round.
  This cannot be worked out from the catalog's data.
- **A new export of the same genome.** The app recognises a file by its
  contents. If you download a new export from 23andMe, it is handled as a new
  file and the change tracking starts over.

## Development

```bash
python3 -m unittest discover -s tests
```

The directory `data/` is in `.gitignore`. Do not commit your own raw data or
the file `data/dnascan.db`.

## Licence

[MIT](LICENSE). The source databases have their own licences; see the table
above.
