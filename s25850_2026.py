"""
Numer albumu: s25850
Data: 2026-05-05
Opis: Rozbudowany generator FASTA z obsługą trybu batch,
      konfigurowalnym składem nukleotydów, transkrypcją i wykresami GC.
"""

import random
import os
import matplotlib.pyplot as plt

def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100_000) -> int:
    """Pobiera od użytkownika liczbę całkowitą z walidacją zakresu."""
    while True:
        user_input = input(prompt)
        try:
            value = int(user_input)
            if min_val <= value <= max_val:
                return value
            else:
                print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}].")
        except ValueError:
            print(f"Błąd: wartość musi być liczbą całkowitą z zakresu [{min_val}, {max_val}].")

def get_custom_probabilities() -> list:
    """Pobiera od użytkownika procentowy udział nukleotydów i waliduje sumę (100%)."""
    while True:
        try:
            print("\nPodaj procentowy udział nukleotydów (suma musi wynosić 100):")
            pa = float(input("Udział A (%): "))
            pc = float(input("Udział C (%): "))
            pg = float(input("Udział G (%): "))
            pt = float(input("Udział T (%): "))

            if abs(pa + pc + pg + pt - 100.0) < 0.001:
                return [pa/100, pc/100, pg/100, pt/100]
            else:
                print(f"Błąd: Suma wynosi {pa + pc + pg + pt}%, a musi być 100%. Spróbuj ponownie.")
        except ValueError:
            print("Błąd: Wprowadź poprawne liczby.")

def generate_sequence(length: int, weights: list = None) -> str:
    """Generuje sekwencję DNA. Opcjonalnie przyjmuje wagi (rozkład nukleotydów)."""
    nucleotides = ['A', 'C', 'G', 'T']
    if weights:
        return "".join(random.choices(nucleotides, weights=weights, k=length))
    return "".join(random.choice(nucleotides) for _ in range(length))

def calculate_stats(sequence: str) -> dict:
    """Oblicza statystyki nukleotydowe."""
    bio_seq = [nt for nt in sequence if nt in "ACGT"]
    total = len(bio_seq)
    if total == 0: return {"A":0, "C":0, "G":0, "T":0, "gc_ratio_A":0}

    counts = {nt: bio_seq.count(nt) for nt in "ACGT"}
    stats = {nt: (counts[nt] / total) * 100 for nt in "ACGT"}
    stats["gc_ratio_A"] = ((counts['G'] + counts['C']) / total) * 100
    return stats

def transcribe_dna(sequence: str) -> str:
    """Przeprowadza transkrypcję DNA na mRNA (T -> U)."""
    # Usuwamy imię (małe litery) przed transkrypcją, by operować na danych biol.
    clean_seq = "".join([nt for nt in sequence if nt in "ACGT"])
    return clean_seq.replace('T', 'U')

def insert_name(sequence: str, name: str) -> str:
    """Wstawia imię (małymi literami) w losową pozycję."""
    name_lower = name.lower()
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name_lower + sequence[pos:]

def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """Zwraca sformatowany rekord FASTA."""
    header = f">{seq_id} {description}".strip()
    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]
    return header + "\n" + "\n".join(lines) + "\n"

def plot_gc_content(sequence: str, seq_id: str, window_size: int = 20):
    """Generuje wykres GC-content przy użyciu okna przesuwnego."""
    # Pracujemy tylko na dużych literach (nukleotydach)
    bio_seq = [nt for nt in sequence if nt in "ACGT"]
    if len(bio_seq) < window_size:
        return

    gc_values = []
    for i in range(len(bio_seq) - window_size + 1):
        window = bio_seq[i : i + window_size]
        gc = (window.count('G') + window.count('C')) / window_size * 100
        gc_values.append(gc)

    plt.figure(figsize=(10, 4))
    plt.plot(gc_values, color='green')
    plt.title(f"GC-content sliding window ({window_size} nt) - {seq_id}")
    plt.xlabel("Pozycja startowa okna")
    plt.ylabel("GC %")
    plt.grid(True)
    plt.savefig(f"{seq_id}_gc_plot.png")
    plt.close()
    print(f"Wykres GC został zapisany jako: {seq_id}_gc_plot.png")


def main():
    print("--- Generator Sekwencji Bioinformatycznych ---")

    # 1. Batch mode
    num_sequences = validate_positive_int("Ile sekwencji wygenerować (Batch mode)? ", 1, 100)
    length = validate_positive_int("Podaj długość każdej sekwencji: ")

    # 2. Konfigurowalny rozkład
    use_custom = input("Czy chcesz zdefiniować własny rozkład nukleotydów? (t/n): ").lower()
    weights = get_custom_probabilities() if use_custom == 't' else None

    # --- Walidacja ID ---
    while True:
        base_id = input("Podaj bazowe ID sekwencji: ").strip()
        if not base_id:
            print("Błąd: ID nie może być puste!")
        elif any(c.isspace() for c in base_id):
            print("Błąd: ID nie może zawierać spacji!")
        else:
            break
    # ------------------------------

    description = input("Podaj opis sekwencji (opcjonalnie): ").strip()
    if not description:
        description = "generated_sequence"

    user_name = input("Podaj imię do wstawienia: ").strip()
    if not user_name:
        user_name = "x"  # Minimalny fallback dla imienia

    multi_fasta_content = ""

    for i in range(1, num_sequences + 1):
        # Tworzenie unikalnego ID dla każdej sekwencji w batchu
        current_id = f"{base_id}_{i:03d}"

        raw_dna = generate_sequence(length, weights)
        stats = calculate_stats(raw_dna)
        mrna_seq = transcribe_dna(raw_dna)
        dna_with_name = insert_name(raw_dna, user_name)

        multi_fasta_content += format_fasta(current_id, description, dna_with_name)
        multi_fasta_content += format_fasta(f"{current_id}_mRNA", f"Transkrypcja {description}", mrna_seq)

        if i == 1:
            plot_gc_content(raw_dna, current_id)
            print(f"\nStatystyki dla pierwszej sekwencji ({current_id}):")
            print(f"  A: {stats['A']:.2f}%")
            print(f"  C: {stats['C']:.2f}%")
            print(f"  G: {stats['G']:.2f}%")
            print(f"  T: {stats['T']:.2f}%")
            print(f"  GC-content: {stats['gc_ratio_A']:.2f}%")

    filename = f"{base_id}_batch.fasta"
    try:
        with open(filename, "w", encoding="utf-8") as f:
            f.write(multi_fasta_content)
            f.write("# EOF_1\n")
        print(f"\nWszystkie sekwencje zapisano w: {filename}")
    except IOError as e:
        print(f"Błąd zapisu pliku: {e}")


if __name__ == "__main__":
    main()