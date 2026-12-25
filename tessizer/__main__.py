"""Run with: python -m tessizer"""

from .store import Store


def ask(question, optional=False):
    while True:
        answer = input(question + " ").strip()
        if optional and not answer:
            return None
        try:
            return float(answer)
        except ValueError:
            print("Please enter a number.")


def main():
    mode = ""
    while mode not in ("heating", "cooling"):
        mode = input("Heating or cooling? ").strip().lower()
    delivery = ask("What temperature do you need (C)?")
    source = ask("What temperature is it charged at (C)? Press Enter if unknown.", True)
    energy = ask("How much energy do you need (kJ)?")
    hours = ask("Over how many hours?")
    u = ask("Overall heat transfer coefficient (W/m2 K)? Press Enter if unknown.", True)
    try:
        store = Store(mode, delivery, energy, hours, source, overall_u=u)
    except ValueError as error:
        raise SystemExit(f"Sorry, {error}.")

    print()
    if store.source_assumed:
        print(f"Assuming it is charged at {store.source:g} C.\n")
    print("Best match\n")
    print(store.best())
    fits = store.fits()
    print("\nOther options\n" if fits else "\nNothing fits exactly. Closest materials:\n")
    print(fits[1:10] if fits else store.near())


if __name__ == "__main__":
    main()
