# DNA-tutkimusvertailu

*In English: see [DNA Research Comparison](#dna-research-comparison-in-english) at the end of this page.
The app itself has an English interface.*

Lukee 23andMe-raakadatasi, vertaa sitä julkisiin tutkimustietokantoihin ja
näyttää päivitysten välillä, mitä osumissasi on muuttunut. Kaikki tapahtuu
omalla koneellasi.

**Tämä ei ole lääketieteellinen diagnoosi.** Varmista vakava löydös kliinisellä
geenitestillä äläkä muuta lääkitystä puhumatta lääkärin kanssa.

## Käyttö

Tarvitset vain Python 3.9:n tai uudemman. Asennettavia riippuvuuksia ei ole.

```bash
git clone https://github.com/turso-otus/dnascan.git
cd dnascan
python3 -m dnascan
```

Ilman gitiä: lataa GitHubista **Code → Download ZIP**, pura se ja aja viimeinen
komento puretussa hakemistossa.

Sovellus avautuu selaimeen osoitteeseen `http://127.0.0.1:8765/`.

1. Lataa raakadata 23andMe-tililtäsi (Settings → 23andMe Data → Download raw
   data), pura zip ja valitse tekstitiedosto painikkeesta **Valitse raakadatatiedosto**.
2. Paina **Päivitä lähteet**. Ensimmäinen kerta lataa noin 550 Mt ja muodostaa
   lähtötason.
3. Paina myöhemmin uudelleen **Päivitä lähteet**. Välilehti **Uutta** näyttää
   osumat, jotka ovat tulleet, muuttuneet tai poistuneet. **Merkitse nähdyiksi**
   tyhjentää listan.

Valinnat: `--port 8766` vaihtaa portin, `--data <hakemisto>` tallennuspaikan
(oletus `./data`), `--no-browser` jättää selaimen avaamatta.

**Kieli.** Käyttöliittymä on suomeksi ja englanniksi. Kielen voi vaihtaa oikean
yläkulman painikkeista **FI** ja **EN**, ja selain muistaa valinnan. Ensimmäisellä kerralla
sivu on suomeksi, jos suomi on selaimesi kielten joukossa, muuten englanniksi.
`--lang en` tai `--lang fi` avaa sovelluksen suoraan valitulla kielellä.

## Yksityisyys

- DNA-tiedostosi ja tulokset tallentuvat vain tiedostoon `data/dnascan.db`.
- Verkosta haetaan ainoastaan julkiset tietokannat kokonaisina tiedostoina
  kiinteistä osoitteista. Pyyntöihin ei lisätä mitään datastasi.
- Palvelin kuuntelee vain osoitetta 127.0.0.1 ja hylkää pyynnöt, jotka tulevat
  toiselta sivustolta.
- Kun avaat osuman lähdelinkin (ClinVar, GWAS Catalog, PubMed, CPIC), selaimesi
  hakee sen sivun, ja sivusto näkee, mitä muutosta katsoit. Sovellus itse ei
  lähetä tätä tietoa minnekään.
- Sovelluksessa ei ole kirjautumista. Muut saman koneen käyttäjät voivat avata
  sen, kun se on käynnissä.
- Kaiken saa pois poistamalla hakemiston `data/`.

## Lähteet

| Välilehti | Lähde | Mitä näytetään | Lisenssi |
|---|---|---|---|
| Terveys | [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | Patogeeniset, lääkevaste- ja riskitekijäluokitukset, joista sinulla on vähintään yksi kopio | Julkinen |
| Tutkimusyhteydet | [GWAS Catalog](https://www.ebi.ac.uk/gwas/) | Yhteydet, joissa p ≤ 5e-8 ja sinulla on riskialleeli | CC0 |
| Lääkkeet | [CPIC](https://cpicpgx.org/) | Raakadatasta päätellyt lääkegeenien alleelit ja suositukset geeneille, joissa näkyi muutos | CC0 |
| Lääkkeet | [ClinPGx](https://www.clinpgx.org/) | Yksittäisten geenimerkkien lääkevasteannotaatiot | CC BY-SA 4.0 |

ClinPGx:n ladattava tiedosto on päivätty 5.7.2025, joten lääkeosion uudet
löydökset tulevat käytännössä CPIC:stä.

## Miten kortteja luetaan

Jokaisella kortilla on suomenkielinen selityslause ja kaksi erillistä asteikkoa.

- **Varmuus** kertoo, kuinka varmasti yhteys on todellinen: tutkimusyhteyksissä p-arvo,
  ClinVarissa tarkastustaso (tähdet), lääkkeissä näyttötaso tai suosituksen vahvuus.
- **Vaikutus** kertoo, kuinka suureen eroon alleeli tutkimuksessa liittyi. Se näytetään vain
  tutkimusyhteyksissä. Hyvin varma yhteys voi olla vaikutukseltaan olematon, eikä yhteys
  todista, että alleeli aiheuttaa eron.

Vaikutuksen suuruusluokat ovat sovelluksen omia, eivät lähteen:

| Luokka | Vetosuhde (etäisyys ykkösestä) | Muutos keskihajontoina |
|---|---|---|
| Hyvin pieni | alle 1,1 | alle 0,05 |
| Pieni | alle 1,5 | alle 0,2 |
| Kohtalainen | alle 3 | alle 0,5 |
| Suuri | 3 tai enemmän | 0,5 tai enemmän |

Suurin osa tutkimuksista ilmoittaa vaikutuksen yksikössä, jota GWAS Catalog ei kerro.
Silloin kortti näyttää suunnan ja luvun mutta sanoo suuruudesta "ei luokiteltavissa".
Jos lähde ei kerro suuntaakaan, kortti sanoo niin eikä arvaa. Sovellus tulkitsee luvun
näin:

- **Vetosuhde** vain, kun luvulla on numeerinen luottamusväli, jonka molemmat päät ovat
  nollan yläpuolella. Ilman väliä kortti näyttää luvun mutta ei suuntaa eikä suuruutta.
- **Z-arvo** on testisuure, joka kuvaa varmuutta. Kortti kertoo siitä suunnan mutta ei
  suuruutta.
- **Prosentit keskihajonnasta** ("% SD") näytetään sellaisenaan eikä luokitella.
- Vetosuhteesta kortti sanoo "karkeasti 20 % suurempi", kun vetosuhde on alle 1,5.
  Suuremmilla se sanoo "enintään noin", koska vetosuhde liioittelee todennäköisyyden
  muutosta sitä enemmän, mitä yleisempi ominaisuus on.

Lause nimeää sen, mitä tutkimus mittasi. Jos se on eri asia kuin otsikon aihepiiri
(esimerkiksi hoitovaste eikä itse sairaus), lauseessa on tutkimuksen oma englanninkielinen
nimi ja suomenkielinen aihepiiri sulkeissa.

"Vaikutusalleeli" on se alleeli, jolle tutkimus ilmoittaa vaikutuksen. GWAS Catalog kutsuu
sitä riskialleeliksi silloinkin, kun se pienentää todennäköisyyttä.

**Suomennokset.** Ominaisuuksien ja tilojen nimet tulevat sanastosta
`dnascan/traits_fi.tsv` (noin 1 100 yleisintä termiä). Sanasto on tehty lähteiden koko
julkisesta sanastosta, ei sinun osumistasi, eikä mitään lähetetä käännettäväksi. Suomennokset
on tehnyt Claude, eikä lääketieteen ammattilainen ole tarkistanut niitä; alkuperäinen
englanninkielinen nimi näkyy kortilla. Lääkekorttien vapaa teksti on englanniksi. Voit
korjata sanastoa muokkaamalla tiedostoa: muoto on `englanti<sarkain>suomi<sarkain>lab|trait`.

**Mittausten suodatin.** Tutkimusyhteydet näyttää oletuksena sairaudet ja ominaisuudet.
Veren proteiinien, rasvojen ja aineenvaihduntatuotteiden pitoisuuksia koskevat osumat
(suurin osa kaikista) ovat suodattimen "Laboratorio- ja pitoisuusmittaukset" takana.
Sanastosta puuttuva termi tulkitaan mittaukseksi vain nimensä perusteella (esimerkiksi
"X measurement" tai "amount of X in blood"), joten jokin mittaus voi näkyä ominaisuuksien
joukossa ja päinvastoin. Nimi, jossa on kliininen tai käyttäytymistä kuvaava sana
(esimerkiksi "asthma exacerbation measurement"), jää ominaisuuksiin. "Kaikki
tutkimusyhteydet" näyttää molemmat.

## Lääkegeenien tilat

Kattavuustaulukko kertoo jokaisesta geenistä, mihin tulos perustuu:

| Tila | Merkitys | Suositus näytetään |
|---|---|---|
| Arvioitu | Kaikki dataan sopivat alleeliparit antavat saman tuloksen, eikä yhdenkään alleelin määrittävä kohta jäänyt mittaamatta | Kyllä |
| Osittain arvioitu | Datassa näkyi muutos, mutta muita alleeleja ei voitu sulkea pois | Vain poikkeavasta tuloksesta, merkittynä epävarmaksi |
| Oletus, ei todettu | Mitatuissa kohdissa ei näkynyt muutosta, mutta kaikkea ei voitu tarkistaa | Ei |
| Epäselvä | Data sopii alleelipareihin, jotka johtavat eri tulokseen | Ei |
| Ei arvioitavissa | Geeniä ei voi päätellä sirudatasta | Ei |

Useimmat geenit ovat tilassa "oletus". Se ei tarkoita, että geeni on normaali,
vaan että siru ei riitä toteamaan sitä. Sirulta puuttuva tai epäonnistunut
mittaus näyttää täsmälleen samalta kuin muutoksen puuttuminen, joten sovellus ei
anna oletuksen perusteella "tavanomainen annos" -suosituksia.

Kahden geenin suosituksissa (esim. CYP2C19 ja CYP2D6) geeni, jota ei voitu
arvioida, käsitellään testaamattomana. Kortti kertoo, mikä geeni puuttuu.

## Mitä sovellus ei näe

- **Sirun virhepositiiviset.** Harvinaisten muutosten kohdalla sirudata on
  usein väärässä. Patogeeninen osuma on syy varmistaa asia, ei tulos.
- **Geenin puuttuminen tai monistuminen.** CYP2D6:n, CYP2C19:n ja muiden
  geenien kopiolukua ei voi nähdä sirudatasta, joten niiden tulos on enintään
  "osittain arvioitu".
- **HLA-geenit** (esim. HLA-B*57:01) jäävät tilaan "ei arvioitavissa".
- **Puuttuvat kohdat.** Lääkegeenin tulos pätee vain kohtiin, jotka siru
  mittaa. Kattavuustaulukon "kohtia sirulla" kertoo määrän, ja alleelit, joita
  ei voitu sulkea pois, luetellaan huomioissa.
- **Lievempi tulos kuin todellinen.** Jos sinulla on muutos kohdassa, jota siru
  ei mittaa, osittain arvioitu tulos voi näyttää lievemmältä kuin se on.
  Esimerkiksi CYP2D6 voi näkyä muodossa \*10/\*10, vaikka oikea tulos olisi \*4/\*4.
- **Vaiheistus.** Jos kaksi muutosta voi olla samassa tai eri kromosomissa ja
  tulkinnat johtavat eri fenotyyppiin, geeni on "epäselvä" eikä suositusta anneta.
- **Insertiot ja deleetiot.** 23andMe merkitsee ne kirjaimilla I ja D kertomatta,
  kumpi on viitealleeli. ClinVar-osuma näytetään vain, kun sinulla on yksi
  kumpaakin (DI) ja rs-tunnisteella on ClinVarissa täsmälleen yksi insertio tai
  deleetio. Homotsygoottiset kantajat ja monimuotoiset kohdat jäävät siis näkemättä.
- **23andMen sisäiset tunnisteet.** CPIC- ja GWAS-vertailu tehdään
  rs-tunnisteilla, joten `i`-alkuiset merkit jäävät niissä pois. ClinVar-vertailu
  tehdään sijainnilla ja kattaa nekin.
- **Sama kohta kahdesti.** Jos raakadatassa on kaksi merkkiä samassa
  sijainnissa, ClinVar-vertailu käyttää niistä jälkimmäistä.
- **Juosteen suunta GWAS-tuloksissa.** Jos tutkimus on raportoinut A/T- tai
  C/G-merkin riskialleelin vastakkaiselta juosteelta, osuma voi olla väärin päin.
  Tätä ei voi päätellä luettelon tiedoista.
- **Uusi vienti samasta genomista.** Sovellus tunnistaa tiedoston sisällöstä.
  Jos lataat 23andMesta uuden viennin, se käsitellään uutena tiedostona ja
  muutosseuranta alkaa alusta.

## Kehitys

```bash
python3 -m unittest discover -s tests
```

Hakemisto `data/` on `.gitignore`ssa. Älä vie omaa raakadataasi tai tiedostoa
`data/dnascan.db` repoon.

## Lisenssi

[MIT](LICENSE). Lähdetietokannoilla on omat lisenssinsä, ks. taulukko yllä.

## DNA Research Comparison (in English)

Reads your 23andMe raw data, compares it with public research databases (ClinVar, GWAS
Catalog, CPIC, ClinPGx) and shows, between updates, what has changed in your hits.
Everything happens on your own computer.

**This is not a medical diagnosis.** Confirm a serious finding with a clinical genetic
test, and do not change any medication without talking to a doctor.

You need Python 3.9 or newer and nothing else.

```bash
git clone https://github.com/turso-otus/dnascan.git
cd dnascan
python3 -m dnascan --lang en
```

The app opens in your browser at `http://127.0.0.1:8765/`. Choose your raw data file
(23andMe: Settings → 23andMe Data → Download raw data, then unzip), and press
**Update sources**. The first run downloads about 550 MB.

- Switch the language with the **FI** / **EN** buttons in the top right corner.
- Your DNA file and results are stored only in `data/dnascan.db`. The app downloads whole
  public databases from fixed addresses and never adds anything from your data to a request.
- In English the cards use the sources' own English names for traits and conditions. The
  simplified Finnish names come from a glossary that exists only in Finnish.
- The rest of this page (how to read the cards, the states of the drug genes, and what the
  app cannot see) is in Finnish only.
