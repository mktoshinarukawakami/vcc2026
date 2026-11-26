# 入力hash検証の範囲

VERIFIED（固定sourceの読取）: 既存 `work/run_decide.sh` は全candidateを `decide --no-verify-sha` で起動する。`a2_sealed.py:load_contexts_mm` はこの指定時に元A3 NPZのSHA-256再計算を省略し、`ensure_stored_copy` で元ZIPとcache ZIPの全memberのCRC/sizeとZIP_STORED状態を比較する。contract validationとmemmap確認は実施するコードである。

VERIFIED（保存済みcache作成記録）: 元 `A2_linear/_tmp_uncompressed/CACHE_INFO.json` は8contextすべて `orig_sha256_ok: true` を記録する。これは過去のcache作成時の確認記録で、各decide起動時の新しいSHA再計算を意味しない。削除前のmetadataを同directoryの `CACHE_INFO_BEFORE_CLEANUP.json` にbyte-identicalで保存した。

UNKNOWN / NOT_PERFORMED: このCodex引継ぎで元PB全体の現時点SHAを再計算していない。split/selection/gridとコードの小さなhash照合、保存済みdecision JSONのhash・参照値・差分照合と区別する。元入力の変更があったとは主張しない一方、現在の全NPZについてSHA再照合済みとも主張しない。frozen manifest中のNPZ hashは宣言値として報告する。

この記録のために新規モデル評価、データfull-load、cache再作成、Safe変更を行っていない。guide leakageは別途NOT_CHECKEDである。
