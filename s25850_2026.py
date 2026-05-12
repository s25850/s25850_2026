"""
Numer albumu: sXXXXX
Data: 2026-05-05
Opis: Generator losowych sekwencji DNA w formacie FASTA z walidacją danych
      wejściowych i statystykami nukleotydów.
"""

import random
import os


def validate_positive_int(prompt: str, min_val: int = 1, max_val: int = 100_000) -> int:
    """
    Pobiera od użytkownika liczbę całkowitą i sprawdza, czy mieści się w zakresie.
    W razie błędu wyświetla komunikat i ponawia zapytanie.
    """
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


def generate_sequence(length: int) -> str:
    """Zwraca losową sekwencję DNA o zadanej długości składającą się z A, C, G, T."""
    nucleotides = ['A', 'C', 'G', 'T']
    return "".join(random.choice(nucleotides) for _ in range(length))


def calculate_stats(sequence: str) -> dict:
    """
    Oblicza procentowy udział nukleotydów oraz zawartość GC.
    Zgodnie ze standardem kursu, klucz GC to 'gc_ratio_A'.
    """
    if not sequence:
        return {"A": 0, "C": 0, "G": 0, "T": 0, "gc_ratio_A": 0}

    # Filtrujemy tylko znaki nukleotydów (ignorujemy imię małymi literami)
    bio_seq = [nt for nt in sequence if nt in "ACGT"]
    total = len(bio_seq)

    counts = {nt: bio_seq.count(nt) for nt in "ACGT"}
    stats = {nt: (counts[nt] / total) * 100 for nt in "ACGT"}

    # Obliczanie GC-content
    gc_count = counts['G'] + counts['C']
    stats["gc_ratio_A"] = (gc_count / total) * 100

    return stats


def insert_name(sequence: str, name: str) -> str:
    """Wstawia imię (małymi literami) w losową pozycję sekwencji."""
    name_lower = name.lower()
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name_lower + sequence[pos:]


def format_fasta(seq_id: str, description: str, sequence: str, line_width: int = 80) -> str:
    """
    Formatuje rekord FASTA. Nagłówek: >ID Opis.
    Sekwencja łamana co line_width znaków.
    """
    header = f">{seq_id}"
    if description:
        header += f" {description}"

    # Łamanie sekwencji na linie
    lines = [sequence[i:i + line_width] for i in range(0, len(sequence), line_width)]

    fasta_str = header + "\n" + "\n".join(lines) + "\n"
    # Wymagany przez walidator komentarz na końcu pliku
    fasta_str += "# EOF_1\n"
    return fasta_str


def main():
    # 1. Pobieranie długości z walidacją
    length = validate_positive_int("Podaj długość sekwencji: ")

    # 2. Pobieranie ID z walidacją białych znaków
    while True:
        seq_id = input("Podaj ID sekwencji: ").strip()
        if not seq_id:
            print("Błąd: ID nie może być puste.")
        elif any(c.isspace() for c in seq_id):
            print("Błąd: ID nie może zawierać białych znaków.")
        else:
            break

    # 3. Pobieranie opisu i imienia
    description = input("Podaj opis sekwencji: ").strip()
    name = input("Podaj imię: ").strip()

    # 4. Generowanie danych
    raw_sequence = generate_sequence(length)

    # Obliczamy statystyki PRZED wstawieniem imienia (zgodnie z wymogiem)
    stats = calculate_stats(raw_sequence)

    # Wstawiamy imię do sekwencji do zapisu w pliku
    final_sequence = insert_name(raw_sequence, name)

    # 5. Formatowanie i zapis do pliku
    fasta_content = format_fasta(seq_id, description, final_sequence)
    filename = f"{seq_id}.fasta"

    try:
        with open(filename, "w", encoding="utf-8") as f:
            f.write(fasta_content)
        print(f"\nSekwencja zapisana do pliku: {filename}")
    except IOError as e:
        print(f"Błąd zapisu do pliku: {e}")
        return

    # 6. Wyświetlanie statystyk
    print(f"\nStatystyki sekwencji (n={length}):")
    print(f"  A: {stats['A']:.2f}%")
    print(f"  C: {stats['C']:.2f}%")
    print(f"  G: {stats['G']:.2f}%")
    print(f"  T: {stats['T']:.2f}%")
    print(f"  GC-content: {stats['gc_ratio_A']:.2f}%")


if __name__ == "__main__":
    main()