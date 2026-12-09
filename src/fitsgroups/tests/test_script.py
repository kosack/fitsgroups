def test_fib(capsys, monkeypatch):
    from fitsgroups.cli.fib import main

    monkeypatch.setattr("sys.argv", ["fib", "10"])
    main()

    captured = capsys.readouterr()
    assert captured.out == "55\n"
